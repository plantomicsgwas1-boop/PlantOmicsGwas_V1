from __future__ import annotations

import os
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xgboost as xgb
from fastlmm.inference import FastLMM
from pysnptools.snpreader import Bed, SnpData
from scipy.stats import pearsonr
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.ensemble import RandomForestRegressor
from sklearn.feature_selection import VarianceThreshold
from sklearn.linear_model import Ridge
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import GridSearchCV, KFold, train_test_split
from sklearn.pipeline import Pipeline

from plantvarfilter.helpers import HELPERS


plt.switch_backend("Agg")


class GenomicPredictionError(RuntimeError):
    """Raised when genomic prediction cannot be performed reliably."""


class GenotypePreprocessor(BaseEstimator, TransformerMixin):
    """
    Fold-safe genotype preprocessing.

    Operations are learned from the training data only:
      1. Remove markers exceeding the missingness threshold.
      2. Mean-impute missing genotypes using training marker means.
      3. Remove zero-variance markers.
      4. Optionally standardize using training means and SDs.

    The fitted parameters are subsequently applied unchanged to test data.
    """

    def __init__(self, max_missingness: float = 0.20, scale: bool = False):
        self.max_missingness = max_missingness
        self.scale = scale

    def fit(self, X, y=None):
        X = self._validate_array(X)

        if not 0.0 <= float(self.max_missingness) < 1.0:
            raise ValueError("max_missingness must be >= 0 and < 1.")

        finite = np.isfinite(X)
        missingness = 1.0 - finite.mean(axis=0)
        has_data = finite.any(axis=0)

        self.missingness_mask_ = (missingness <= float(self.max_missingness)) & has_data

        if not np.any(self.missingness_mask_):
            raise GenomicPredictionError("No markers passed the missingness filter.")

        X1 = X[:, self.missingness_mask_]

        with np.errstate(invalid="ignore"):
            means = np.nanmean(X1, axis=0)

        if np.any(~np.isfinite(means)):
            raise GenomicPredictionError("Unable to estimate training means for retained markers.")

        X1 = np.where(np.isfinite(X1), X1, means)

        variances = np.var(X1, axis=0)
        self.variance_mask_ = np.isfinite(variances) & (variances > 0.0)

        if not np.any(self.variance_mask_):
            raise GenomicPredictionError("No polymorphic markers remained after preprocessing.")

        self.imputation_means_ = means
        X2 = X1[:, self.variance_mask_]

        self.center_ = X2.mean(axis=0)

        if self.scale:
            scale = X2.std(axis=0, ddof=0)
            scale[~np.isfinite(scale) | (scale == 0.0)] = 1.0
            self.scale_ = scale
        else:
            self.scale_ = np.ones(X2.shape[1], dtype=float)

        self.n_features_in_ = X.shape[1]
        self.n_features_out_ = X2.shape[1]
        return self

    def transform(self, X):
        if not hasattr(self, "missingness_mask_"):
            raise GenomicPredictionError("GenotypePreprocessor has not been fitted.")

        X = self._validate_array(X)

        if X.shape[1] != self.n_features_in_:
            raise ValueError(
                f"Expected {self.n_features_in_} genotype markers, received {X.shape[1]}."
            )

        X1 = X[:, self.missingness_mask_]
        X1 = np.where(np.isfinite(X1), X1, self.imputation_means_)
        X2 = X1[:, self.variance_mask_]

        if self.scale:
            X2 = (X2 - self.center_) / self.scale_

        return X2

    @staticmethod
    def _validate_array(X):
        X = np.asarray(X, dtype=float)

        if X.ndim != 2:
            raise ValueError("Genotype matrix must be two-dimensional.")

        if X.shape[0] == 0 or X.shape[1] == 0:
            raise ValueError("Genotype matrix must not be empty.")

        X = X.copy()
        X[~np.isfinite(X)] = np.nan
        return X


class GenomicPrediction:
    """Genomic prediction with leakage-safe evaluation and final-model prediction."""

    def __init__(self, random_state: int = 42, max_marker_missingness: float = 0.20):
        self.helper = HELPERS()
        self.random_state = int(random_state)
        self.max_marker_missingness = float(max_marker_missingness)

        if not 0.0 <= self.max_marker_missingness < 1.0:
            raise ValueError("max_marker_missingness must be >= 0 and < 1.")

    @staticmethod
    def _log(add_log: Optional[Callable[[str], None]], message: str) -> None:
        if add_log is not None:
            add_log(message)

    @staticmethod
    def _iid_key(iid_row: Sequence[Any]) -> Tuple[str, str]:
        if len(iid_row) < 2:
            raise ValueError("Each IID must contain family and individual identifiers.")
        return str(iid_row[0]), str(iid_row[1])

    @classmethod
    def _iid_keys(cls, iids) -> List[Tuple[str, str]]:
        return [cls._iid_key(row) for row in np.asarray(iids)]

    @staticmethod
    def _ensure_unique_iids(keys: Sequence[Tuple[str, str]], source: str) -> None:
        seen = set()
        duplicates = []

        for key in keys:
            if key in seen:
                duplicates.append(key)
            seen.add(key)

        if duplicates:
            preview = ", ".join(f"{a}:{b}" for a, b in duplicates[:10])
            raise ValueError(f"Duplicate sample IDs in {source}: {preview}")

    def _align_bed_and_phenotype(self, bed_reader, pheno):
        bed_keys = self._iid_keys(bed_reader.iid)
        pheno_keys = self._iid_keys(pheno.iid)

        self._ensure_unique_iids(bed_keys, "genotype data")
        self._ensure_unique_iids(pheno_keys, "phenotype data")

        pheno_data = np.asarray(pheno.read().val, dtype=float)

        if pheno_data.ndim == 1:
            pheno_data = pheno_data.reshape(-1, 1)

        if pheno_data.shape[1] != 1:
            raise ValueError(
                "Genomic prediction requires exactly one phenotype column per analysis."
            )

        if pheno_data.shape[0] != len(pheno_keys):
            raise GenomicPredictionError("Phenotype IID and value counts do not match.")

        pheno_map = {key: i for i, key in enumerate(pheno_keys)}

        bed_indices = []
        pheno_indices = []

        for bed_index, key in enumerate(bed_keys):
            if key not in pheno_map:
                continue

            pheno_index = pheno_map[key]
            value = pheno_data[pheno_index, 0]

            if np.isfinite(value):
                bed_indices.append(bed_index)
                pheno_indices.append(pheno_index)

        if len(bed_indices) < 5:
            raise ValueError(
                f"Not enough samples with both genotype and phenotype data: {len(bed_indices)}"
            )

        aligned_reader = bed_reader[np.asarray(bed_indices, dtype=int), :]
        X = np.asarray(aligned_reader.read().val, dtype=float)
        y = pheno_data[np.asarray(pheno_indices, dtype=int), 0].astype(float)
        iids = np.asarray(aligned_reader.iid)

        if not np.all(np.isfinite(y)):
            raise GenomicPredictionError("Non-finite phenotype remained after alignment.")

        if np.var(y) <= 0.0:
            raise ValueError("Phenotype has zero variance.")

        return X, y, iids, np.asarray(bed_indices, dtype=int)

    @staticmethod
    def _validate_marker_compatibility(training_reader, prediction_reader) -> np.ndarray:
        train_sid = [str(x) for x in training_reader.sid]
        pred_sid = [str(x) for x in prediction_reader.sid]

        if len(train_sid) != len(set(train_sid)):
            raise ValueError("Duplicate marker IDs found in training genotype data.")

        if len(pred_sid) != len(set(pred_sid)):
            raise ValueError("Duplicate marker IDs found in prediction genotype data.")

        if train_sid == pred_sid:
            return np.arange(len(train_sid), dtype=int)

        pred_map = {sid: i for i, sid in enumerate(pred_sid)}
        missing = [sid for sid in train_sid if sid not in pred_map]

        if missing:
            raise ValueError(
                "Prediction genotype data are missing markers used by the training data: "
                + ", ".join(missing[:10])
            )

        return np.asarray([pred_map[sid] for sid in train_sid], dtype=int)

    @staticmethod
    def _safe_pearson(y_true: np.ndarray, y_pred: np.ndarray) -> float:
        if len(y_true) < 2:
            return np.nan

        if np.std(y_true) == 0.0 or np.std(y_pred) == 0.0:
            return np.nan

        return float(pearsonr(y_true, y_pred)[0])

    @classmethod
    def _calculate_metrics(cls, y_true, y_pred) -> Dict[str, float]:
        y_true = np.asarray(y_true, dtype=float).ravel()
        y_pred = np.asarray(y_pred, dtype=float).ravel()

        valid = np.isfinite(y_true) & np.isfinite(y_pred)
        y_true = y_true[valid]
        y_pred = y_pred[valid]

        if len(y_true) < 2:
            raise ValueError("At least two valid observations are required for evaluation.")

        mse = float(mean_squared_error(y_true, y_pred))
        pearson = cls._safe_pearson(y_true, y_pred)

        calibration_design = np.column_stack([np.ones(len(y_pred)), y_pred])

        if np.linalg.matrix_rank(calibration_design) == 2:
            calibration_beta, *_ = np.linalg.lstsq(calibration_design, y_true, rcond=None)
            calibration_intercept = float(calibration_beta[0])
            calibration_slope = float(calibration_beta[1])
        else:
            calibration_intercept = np.nan
            calibration_slope = np.nan

        return {
            "N": int(len(y_true)),
            "Pearson_r": pearson,
            "R2": float(r2_score(y_true, y_pred)),
            "RMSE": float(np.sqrt(mse)),
            "MAE": float(mean_absolute_error(y_true, y_pred)),
            "Bias": float(np.mean(y_pred - y_true)),
            "Calibration_Intercept": calibration_intercept,
            "Calibration_Slope": calibration_slope,
        }

    @staticmethod
    def _resolve_cv_folds(n_samples: int, test_size: float) -> int:
        test_size = float(test_size)

        if not 0.0 < test_size < 1.0:
            raise ValueError("test_size must be between 0 and 1.")

        requested = int(round(1.0 / test_size))
        requested = max(2, min(requested, 10))
        return min(requested, n_samples)

    def _build_prediction_frame(
        self,
        iids,
        y,
        prediction_matrix: np.ndarray,
    ) -> pd.DataFrame:
        mean_prediction = np.nanmean(prediction_matrix, axis=1)
        prediction_count = np.sum(np.isfinite(prediction_matrix), axis=1)

        if prediction_matrix.shape[1] > 1:
            sd_prediction = np.nanstd(prediction_matrix, axis=1, ddof=1)
        else:
            sd_prediction = np.zeros(prediction_matrix.shape[0], dtype=float)

        return pd.DataFrame({
            "ID1": np.asarray(iids)[:, 0].astype(str),
            "BED_ID2": np.asarray(iids)[:, 1].astype(str),
            "Pheno_Value": np.asarray(y, dtype=float),
            "Mean_Predicted_Value": mean_prediction,
            "SD_Predicted_Value": sd_prediction,
            "Prediction_Count": prediction_count.astype(int),
            "Evaluation_Type": "Out-of-fold",
        })

    def _evaluate_sklearn_model(
        self,
        X,
        y,
        iids,
        model_factory: Callable[[int], Any],
        test_size: float,
        model_nr: int,
        scale: bool,
        add_log=None,
    ) -> Tuple[pd.DataFrame, pd.DataFrame]:
        X = np.asarray(X, dtype=float)
        y = np.asarray(y, dtype=float).ravel()

        repeats = max(1, int(model_nr))
        folds = self._resolve_cv_folds(len(y), test_size)

        if folds < 2:
            raise ValueError("At least two CV folds are required.")

        prediction_matrix = np.full((len(y), repeats), np.nan, dtype=float)
        metrics_rows = []

        for repeat in range(repeats):
            self._log(
                add_log,
                f"Cross-validation repeat {repeat + 1}/{repeats} "
                f"({folds}-fold CV)",
            )

            splitter = KFold(
                n_splits=folds,
                shuffle=True,
                random_state=self.random_state + repeat,
            )

            repeat_predictions = np.full(len(y), np.nan, dtype=float)

            for fold, (train_idx, test_idx) in enumerate(splitter.split(X), start=1):
                model = model_factory(self.random_state + repeat * 1000 + fold)

                pipeline = Pipeline([
                    (
                        "genotype",
                        GenotypePreprocessor(
                            max_missingness=self.max_marker_missingness,
                            scale=scale,
                        ),
                    ),
                    ("model", model),
                ])

                pipeline.fit(X[train_idx], y[train_idx])
                pred = np.asarray(pipeline.predict(X[test_idx]), dtype=float).ravel()

                if len(pred) != len(test_idx):
                    raise GenomicPredictionError("Prediction count does not match test-fold size.")

                repeat_predictions[test_idx] = pred

            if np.any(~np.isfinite(repeat_predictions)):
                raise GenomicPredictionError(
                    "Cross-validation did not generate an out-of-fold prediction for every sample."
                )

            prediction_matrix[:, repeat] = repeat_predictions

            repeat_metrics = self._calculate_metrics(y, repeat_predictions)
            repeat_metrics["Evaluation"] = f"CV_repeat_{repeat + 1}"
            repeat_metrics["Repeat"] = repeat + 1
            metrics_rows.append(repeat_metrics)

        summary = self._build_prediction_frame(iids, y, prediction_matrix)
        aggregate_metrics = self._calculate_metrics(y, summary["Mean_Predicted_Value"].values)
        aggregate_metrics["Evaluation"] = "Aggregated_OOF"
        aggregate_metrics["Repeat"] = np.nan
        metrics_rows.append(aggregate_metrics)

        return summary, pd.DataFrame(metrics_rows)

    def _fit_final_sklearn_model(
        self,
        training_reader,
        prediction_reader,
        X_train,
        y_train,
        model,
        scale: bool,
    ) -> pd.DataFrame:
        marker_indices = self._validate_marker_compatibility(
            training_reader,
            prediction_reader,
        )

        X_prediction = np.asarray(
            prediction_reader[:, marker_indices].read().val,
            dtype=float,
        )

        pipeline = Pipeline([
            (
                "genotype",
                GenotypePreprocessor(
                    max_missingness=self.max_marker_missingness,
                    scale=scale,
                ),
            ),
            ("model", model),
        ])

        pipeline.fit(X_train, y_train)
        prediction = np.asarray(pipeline.predict(X_prediction), dtype=float).ravel()

        iids = np.asarray(prediction_reader.iid)

        return pd.DataFrame({
            "ID1": iids[:, 0].astype(str),
            "BED_ID2": iids[:, 1].astype(str),
            "Final_Model_Prediction": prediction,
            "Prediction_Type": "Final model fitted on all labeled samples",
        })

    @staticmethod
    def _companion_path(path: str, suffix: str) -> str:
        p = Path(path)
        extension = p.suffix if p.suffix else ".csv"
        return str(p.with_name(f"{p.stem}{suffix}{extension}"))

    @staticmethod
    def _prepare_output_path(path: str) -> None:
        parent = Path(path).expanduser().resolve().parent
        parent.mkdir(parents=True, exist_ok=True)

    def _save_gp_outputs(
        self,
        summary: pd.DataFrame,
        metrics: pd.DataFrame,
        final_predictions: pd.DataFrame,
        genomic_predict_name: str,
    ) -> None:
        self._prepare_output_path(genomic_predict_name)

        summary.to_csv(genomic_predict_name, index=False)
        metrics.to_csv(
            self._companion_path(genomic_predict_name, "_metrics"),
            index=False,
        )
        final_predictions.to_csv(
            self._companion_path(genomic_predict_name, "_final_predictions"),
            index=False,
        )

    def run_gp_rf(
        self,
        bed_fixed,
        pheno,
        bed_file,
        test_size,
        estimators,
        genomic_predict_name,
        chrom_mapping,
        add_log,
        model_nr,
        nr_jobs,
    ):
        """Random Forest genomic prediction with repeated out-of-fold CV."""
        start = time.time()

        X, y, iids, _ = self._align_bed_and_phenotype(bed_fixed, pheno)

        def model_factory(seed):
            return RandomForestRegressor(
                n_estimators=int(estimators),
                n_jobs=int(nr_jobs),
                random_state=int(seed),
            )

        summary, metrics = self._evaluate_sklearn_model(
            X,
            y,
            iids,
            model_factory=model_factory,
            test_size=float(test_size),
            model_nr=int(model_nr),
            scale=False,
            add_log=add_log,
        )

        bed_data = Bed(
            str(bed_file),
            count_A1=False,
            chrom_map=chrom_mapping,
        )

        final_model = RandomForestRegressor(
            n_estimators=int(estimators),
            n_jobs=int(nr_jobs),
            random_state=self.random_state,
        )

        final_predictions = self._fit_final_sklearn_model(
            bed_fixed,
            bed_data,
            X,
            y,
            final_model,
            scale=False,
        )

        self._save_gp_outputs(
            summary,
            metrics,
            final_predictions,
            genomic_predict_name,
        )

        runtime = round((time.time() - start) / 60.0, 2)
        self._log(add_log, f"Final run time (minutes): {runtime}")
        return summary

    def run_gp_ridge(
        self,
        bed_fixed,
        pheno,
        bed_file,
        test_size,
        alpha,
        genomic_predict_name,
        chrom_mapping,
        add_log,
        model_nr,
    ):
        """Ridge genomic prediction with fold-safe imputation and scaling."""
        start = time.time()

        X, y, iids, _ = self._align_bed_and_phenotype(bed_fixed, pheno)

        def model_factory(seed):
            return Ridge(alpha=float(alpha))

        summary, metrics = self._evaluate_sklearn_model(
            X,
            y,
            iids,
            model_factory=model_factory,
            test_size=float(test_size),
            model_nr=int(model_nr),
            scale=True,
            add_log=add_log,
        )

        bed_data = Bed(
            str(bed_file),
            count_A1=False,
            chrom_map=chrom_mapping,
        )

        final_model = Ridge(alpha=float(alpha))

        final_predictions = self._fit_final_sklearn_model(
            bed_fixed,
            bed_data,
            X,
            y,
            final_model,
            scale=True,
        )

        self._save_gp_outputs(
            summary,
            metrics,
            final_predictions,
            genomic_predict_name,
        )

        runtime = round((time.time() - start) / 60.0, 2)
        self._log(add_log, f"Final run time (minutes): {runtime}")
        return summary

    def run_gp_gblup(
        self,
        bed_fixed,
        pheno,
        bed_file,
        test_size,
        genomic_predict_name,
        chrom_mapping,
        add_log,
        model_nr,
    ):
        """rrBLUP/GBLUP with the ridge penalty set by REML (lambda = s2_e/s2_u).

        Variance components are re-estimated inside every training fold, so
        cross-validated accuracy is not inflated by information from test folds.
        """
        from plantvarfilter.gblup import GBLUPRegressor

        start = time.time()
        X, y, iids, _ = self._align_bed_and_phenotype(bed_fixed, pheno)

        summary, metrics = self._evaluate_sklearn_model(
            X, y, iids,
            model_factory=lambda seed: GBLUPRegressor(),
            test_size=float(test_size),
            model_nr=int(model_nr),
            scale=False,
            add_log=add_log,
        )

        bed_data = Bed(str(bed_file), count_A1=False, chrom_map=chrom_mapping)
        final_model = GBLUPRegressor()
        final_predictions = self._fit_final_sklearn_model(
            bed_fixed, bed_data, X, y, final_model, scale=False,
        )
        self._save_gp_outputs(summary, metrics, final_predictions, genomic_predict_name)

        components = pd.DataFrame([{
            "lambda_ridge": final_model.delta_,
            "sigma2_g_vanraden": final_model.s2_g_,
            "sigma2_e": final_model.s2_e_,
            "h2_genomic": final_model.h2_,
            "intercept": final_model.intercept_,
            "n_markers": final_model.n_features_in_,
            "n_samples": len(y),
        }])
        components.to_csv(
            self._companion_path(genomic_predict_name, "_variance_components"), index=False)
        pd.DataFrame({
            "SNP": np.asarray(bed_fixed.sid)[self._final_marker_mask(X)],
            "MarkerEffect": final_model.coef_,
        }).to_csv(self._companion_path(genomic_predict_name, "_marker_effects"), index=False)

        self._log(add_log, f"REML: lambda = s2_e/s2_u = {final_model.delta_:.4g}, "
                           f"genomic h2 = {final_model.h2_:.3f}")
        runtime = round((time.time() - start) / 60.0, 2)
        self._log(add_log, f"Final run time (minutes): {runtime}")
        return summary

    def _final_marker_mask(self, X) -> np.ndarray:
        """Markers kept by GenotypePreprocessor when fitted on all of X."""
        prep = GenotypePreprocessor(max_missingness=self.max_marker_missingness, scale=False).fit(X)
        keep = np.flatnonzero(prep.missingness_mask_)[prep.variance_mask_]
        return keep

    def run_gp_xg(
        self,
        bed_fixed,
        pheno,
        bed_file,
        test_size,
        estimators,
        genomic_predict_name,
        chrom_mapping,
        add_log,
        model_nr,
        max_dep_set,
        nr_jobs,
    ):
        """XGBoost genomic prediction with repeated out-of-fold CV."""
        start = time.time()

        X, y, iids, _ = self._align_bed_and_phenotype(bed_fixed, pheno)

        def model_factory(seed):
            return xgb.XGBRegressor(
                objective="reg:squarederror",
                n_estimators=int(estimators),
                learning_rate=0.1,
                max_depth=int(max_dep_set),
                n_jobs=int(nr_jobs),
                random_state=int(seed),
                eval_metric="rmse",
            )

        summary, metrics = self._evaluate_sklearn_model(
            X,
            y,
            iids,
            model_factory=model_factory,
            test_size=float(test_size),
            model_nr=int(model_nr),
            scale=False,
            add_log=add_log,
        )

        bed_data = Bed(
            str(bed_file),
            count_A1=False,
            chrom_map=chrom_mapping,
        )

        final_model = xgb.XGBRegressor(
            objective="reg:squarederror",
            n_estimators=int(estimators),
            learning_rate=0.1,
            max_depth=int(max_dep_set),
            n_jobs=int(nr_jobs),
            random_state=self.random_state,
            eval_metric="rmse",
        )

        final_predictions = self._fit_final_sklearn_model(
            bed_fixed,
            bed_data,
            X,
            y,
            final_model,
            scale=False,
        )

        self._save_gp_outputs(
            summary,
            metrics,
            final_predictions,
            genomic_predict_name,
        )

        runtime = round((time.time() - start) / 60.0, 2)
        self._log(add_log, f"Final run time (minutes): {runtime}")
        return summary

    def run_lmm_gp(
        self,
        bed_fixed,
        pheno,
        genomic_predict_name,
        model_nr,
        add_log,
        bed_file,
        chrom_mapping,
    ):
        """
        FastLMM genomic prediction using true test-fold prediction.

        Every accuracy estimate is based exclusively on samples that were
        excluded from model fitting in the corresponding fold.
        """
        start = time.time()

        X, y, iids, bed_indices = self._align_bed_and_phenotype(
            bed_fixed,
            pheno,
        )

        labeled_reader = bed_fixed[bed_indices, :]
        n = len(y)

        repeats = max(1, int(model_nr))
        folds = min(5, n)

        if folds < 2:
            raise ValueError("At least two folds are required for FastLMM validation.")

        prediction_matrix = np.full((n, repeats), np.nan, dtype=float)
        metric_rows = []

        for repeat in range(repeats):
            self._log(
                add_log,
                f"FastLMM cross-validation repeat {repeat + 1}/{repeats} "
                f"({folds}-fold CV)",
            )

            splitter = KFold(
                n_splits=folds,
                shuffle=True,
                random_state=self.random_state + repeat,
            )

            repeat_predictions = np.full(n, np.nan, dtype=float)

            for fold, (train_idx, test_idx) in enumerate(
                splitter.split(np.arange(n)),
                start=1,
            ):
                train_reader = labeled_reader[train_idx, :]
                test_reader = labeled_reader[test_idx, :]

                y_train = SnpData(
                    iid=np.asarray(train_reader.iid),
                    sid=np.asarray(["phenotype"]),
                    val=y[train_idx].reshape(-1, 1),
                )

                fastlmm = FastLMM(GB_goal=2)
                fastlmm.fit(
                    K0_train=train_reader,
                    y=y_train,
                    count_A1=False,
                )

                mean, _ = fastlmm.predict(
                    K0_whole_test=test_reader,
                    count_A1=False,
                )

                predicted_map = {
                    self._iid_key(iid): float(value)
                    for iid, value in zip(mean.iid, mean.val[:, 0])
                }

                for local_position, global_index in enumerate(test_idx):
                    key = self._iid_key(test_reader.iid[local_position])

                    if key not in predicted_map:
                        raise GenomicPredictionError(
                            f"FastLMM returned no prediction for sample {key}."
                        )

                    repeat_predictions[global_index] = predicted_map[key]

            if np.any(~np.isfinite(repeat_predictions)):
                raise GenomicPredictionError(
                    "FastLMM CV did not generate an out-of-fold prediction "
                    "for every phenotype sample."
                )

            prediction_matrix[:, repeat] = repeat_predictions

            metrics = self._calculate_metrics(y, repeat_predictions)
            metrics["Evaluation"] = f"CV_repeat_{repeat + 1}"
            metrics["Repeat"] = repeat + 1
            metric_rows.append(metrics)

        summary = self._build_prediction_frame(
            iids,
            y,
            prediction_matrix,
        )

        aggregate = self._calculate_metrics(
            y,
            summary["Mean_Predicted_Value"].values,
        )
        aggregate["Evaluation"] = "Aggregated_OOF"
        aggregate["Repeat"] = np.nan
        metric_rows.append(aggregate)

        metrics_df = pd.DataFrame(metric_rows)

        bed_data = Bed(
            str(bed_file),
            count_A1=False,
            chrom_map=chrom_mapping,
        )

        self._validate_marker_compatibility(
            bed_fixed,
            bed_data,
        )

        y_all = SnpData(
            iid=np.asarray(labeled_reader.iid),
            sid=np.asarray(["phenotype"]),
            val=y.reshape(-1, 1),
        )

        final_model = FastLMM(GB_goal=2)
        final_model.fit(
            K0_train=labeled_reader,
            y=y_all,
            count_A1=False,
        )

        final_mean, _ = final_model.predict(
            K0_whole_test=bed_data,
            count_A1=False,
        )

        final_predictions = pd.DataFrame({
            "ID1": final_mean.iid[:, 0].astype(str),
            "BED_ID2": final_mean.iid[:, 1].astype(str),
            "Final_Model_Prediction": final_mean.val[:, 0].astype(float),
            "Prediction_Type": "Final model fitted on all labeled samples",
        })

        self._save_gp_outputs(
            summary,
            metrics_df,
            final_predictions,
            genomic_predict_name,
        )

        runtime = round((time.time() - start) / 60.0, 2)
        self._log(add_log, f"Final run time (minutes): {runtime}")
        return summary

    @staticmethod
    def _normalize_xgb_param_grid(
        param_grid: Dict[str, Sequence[Any]]
    ) -> Dict[str, Sequence[Any]]:
        normalized = {}

        aliases = {
            "alpha": "reg_alpha",
            "lambda": "reg_lambda",
        }

        for key, values in param_grid.items():
            key = aliases.get(key, key)

            if key.startswith("model__"):
                normalized[key] = values
            else:
                normalized[f"model__{key}"] = values

        return normalized

    def find_best_parameters(
        self,
        snps_for_training,
        pheno_for_training,
        param_grid,
    ):
        """
        Tune XGBoost parameters by CV.

        Preprocessing is fitted independently inside every CV training fold,
        preventing genotype imputation/filtering leakage.
        """
        X = np.asarray(snps_for_training, dtype=float)
        y = np.asarray(pheno_for_training, dtype=float).ravel()

        valid = np.isfinite(y)
        X = X[valid]
        y = y[valid]

        if len(y) < 5:
            raise ValueError("At least five samples are required for parameter tuning.")

        if np.var(y) <= 0.0:
            raise ValueError("Phenotype has zero variance.")

        folds = min(5, len(y))

        pipeline = Pipeline([
            (
                "genotype",
                GenotypePreprocessor(
                    max_missingness=self.max_marker_missingness,
                    scale=False,
                ),
            ),
            (
                "model",
                xgb.XGBRegressor(
                    objective="reg:squarederror",
                    random_state=self.random_state,
                    eval_metric="rmse",
                    n_jobs=-1,
                ),
            ),
        ])

        grid = self._normalize_xgb_param_grid(param_grid)

        cv = KFold(
            n_splits=folds,
            shuffle=True,
            random_state=self.random_state,
        )

        search = GridSearchCV(
            estimator=pipeline,
            param_grid=grid,
            cv=cv,
            scoring="neg_root_mean_squared_error",
            n_jobs=-1,
            refit=True,
            return_train_score=False,
        )

        search.fit(X, y)

        best_params = {
            key.replace("model__", "", 1): value
            for key, value in search.best_params_.items()
        }

        return best_params

    def model_validation(
        self,
        bed_fixed,
        pheno,
        bed_file,
        test_size,
        estimators,
        genomic_predict_name,
        chrom_mapping,
        add_log,
        model_nr,
        max_dep_set,
        validation_size=0.1,
    ):
        """
        XGBoost model selection with an untouched final holdout.

        Workflow:
          1. Align genotype and phenotype.
          2. Split the final holdout before parameter tuning.
          3. Tune parameters only inside the development set.
          4. Perform repeated OOF CV inside the development set.
          5. Fit the selected model on the full development set.
          6. Evaluate once on the untouched holdout.
          7. Fit the final deployment model on all labeled samples.
        """
        start = time.time()

        validation_size = float(validation_size)

        if not 0.0 < validation_size < 0.5:
            raise ValueError("validation_size must be > 0 and < 0.5.")

        X, y, iids, _ = self._align_bed_and_phenotype(
            bed_fixed,
            pheno,
        )

        indices = np.arange(len(y))

        development_idx, holdout_idx = train_test_split(
            indices,
            test_size=validation_size,
            random_state=self.random_state,
        )

        X_dev = X[development_idx]
        y_dev = y[development_idx]
        iid_dev = iids[development_idx]

        X_holdout = X[holdout_idx]
        y_holdout = y[holdout_idx]
        iid_holdout = iids[holdout_idx]

        candidate_estimators = sorted(
            set([
                max(50, int(estimators) // 2),
                int(estimators),
                max(100, int(estimators) * 2),
            ])
        )

        candidate_depths = sorted(
            set([
                3,
                int(max_dep_set),
                max(3, int(max_dep_set) + 2),
            ])
        )

        param_grid = {
            "n_estimators": candidate_estimators,
            "learning_rate": [0.03, 0.1],
            "max_depth": candidate_depths,
            "reg_alpha": [0.0, 0.1],
            "reg_lambda": [1.0, 5.0],
        }

        self._log(
            add_log,
            "Selecting XGBoost parameters using development-set CV only.",
        )

        best_params = self.find_best_parameters(
            X_dev,
            y_dev,
            param_grid,
        )

        self._log(
            add_log,
            f"Selected XGBoost parameters: {best_params}",
        )

        def model_factory(seed):
            params = dict(best_params)
            params.update({
                "objective": "reg:squarederror",
                "random_state": int(seed),
                "eval_metric": "rmse",
                "n_jobs": -1,
            })
            return xgb.XGBRegressor(**params)

        development_summary, development_metrics = self._evaluate_sklearn_model(
            X_dev,
            y_dev,
            iid_dev,
            model_factory=model_factory,
            test_size=float(test_size),
            model_nr=int(model_nr),
            scale=False,
            add_log=add_log,
        )

        selected_pipeline = Pipeline([
            (
                "genotype",
                GenotypePreprocessor(
                    max_missingness=self.max_marker_missingness,
                    scale=False,
                ),
            ),
            (
                "model",
                model_factory(self.random_state),
            ),
        ])

        selected_pipeline.fit(X_dev, y_dev)
        holdout_prediction = np.asarray(
            selected_pipeline.predict(X_holdout),
            dtype=float,
        ).ravel()

        holdout_metrics = self._calculate_metrics(
            y_holdout,
            holdout_prediction,
        )
        holdout_metrics["Evaluation"] = "Untouched_Final_Holdout"
        holdout_metrics["Repeat"] = np.nan

        holdout_df = pd.DataFrame({
            "ID1": iid_holdout[:, 0].astype(str),
            "BED_ID2": iid_holdout[:, 1].astype(str),
            "Pheno_Value": y_holdout,
            "Mean_Predicted_Value": holdout_prediction,
            "SD_Predicted_Value": np.zeros(len(y_holdout)),
            "Prediction_Count": np.ones(len(y_holdout), dtype=int),
            "Evaluation_Type": "Untouched final holdout",
        })

        metrics_df = pd.concat([
            development_metrics,
            pd.DataFrame([holdout_metrics]),
        ], ignore_index=True)

        self._prepare_output_path(genomic_predict_name)

        development_summary.to_csv(
            self._companion_path(
                genomic_predict_name,
                "_development_oof",
            ),
            index=False,
        )

        holdout_df.to_csv(
            self._companion_path(
                genomic_predict_name,
                "_holdout",
            ),
            index=False,
        )

        metrics_df.to_csv(
            self._companion_path(
                genomic_predict_name,
                "_validation_metrics",
            ),
            index=False,
        )

        pd.DataFrame([
            {
                "Parameter": key,
                "Selected_Value": value,
            }
            for key, value in best_params.items()
        ]).to_csv(
            self._companion_path(
                genomic_predict_name,
                "_best_parameters",
            ),
            index=False,
        )

        final_model = model_factory(self.random_state)

        bed_data = Bed(
            str(bed_file),
            count_A1=False,
            chrom_map=chrom_mapping,
        )

        final_predictions = self._fit_final_sklearn_model(
            bed_fixed,
            bed_data,
            X,
            y,
            final_model,
            scale=False,
        )

        final_predictions.to_csv(
            self._companion_path(
                genomic_predict_name,
                "_final_predictions",
            ),
            index=False,
        )

        holdout_df.to_csv(
            genomic_predict_name,
            index=False,
        )

        runtime = round((time.time() - start) / 60.0, 2)
        self._log(add_log, f"Final model-validation run time (minutes): {runtime}")

        return {
            "best_parameters": best_params,
            "development_oof": development_summary,
            "holdout_predictions": holdout_df,
            "metrics": metrics_df,
            "final_predictions": final_predictions,
        }

    def plot_gp(self, df, gp_plot_name, algorithm):
        """Bland-Altman diagnostic plot for observed and OOF-predicted values."""
        required = {"Pheno_Value", "Mean_Predicted_Value"}

        if not required.issubset(df.columns):
            raise ValueError(
                "DataFrame must contain Pheno_Value and Mean_Predicted_Value."
            )

        plot_df = df[
            ["Pheno_Value", "Mean_Predicted_Value"]
        ].replace([np.inf, -np.inf], np.nan).dropna()

        if len(plot_df) < 2:
            raise ValueError("At least two valid observations are required for plotting.")

        mean_values = (
            plot_df["Pheno_Value"]
            + plot_df["Mean_Predicted_Value"]
        ) / 2.0

        differences = (
            plot_df["Pheno_Value"]
            - plot_df["Mean_Predicted_Value"]
        )

        mean_diff = float(differences.mean())
        std_diff = float(differences.std(ddof=1))

        fig, ax = plt.subplots(figsize=(10, 6))
        ax.scatter(mean_values, differences)
        ax.axhline(mean_diff, linestyle="--", label="Mean difference")
        ax.axhline(
            mean_diff + 1.96 * std_diff,
            linestyle="--",
            label="Upper 95% limit",
        )
        ax.axhline(
            mean_diff - 1.96 * std_diff,
            linestyle="--",
            label="Lower 95% limit",
        )

        ax.set_xlabel("Mean of observed and predicted phenotype")
        ax.set_ylabel("Observed - predicted phenotype")

        algorithm_label = str(algorithm).replace(" (AI)", "")
        ax.set_title(f"Bland-Altman Plot ({algorithm_label})")
        ax.legend()

        fig.tight_layout()
        fig.savefig(gp_plot_name)
        fig.savefig(
            gp_plot_name.replace(
                "Bland_Altman_plot",
                "Bland_Altman_plot_high",
            ),
            dpi=300,
        )
        plt.close(fig)

    def plot_gp_scatter(
        self,
        df,
        gp_plot_name_scatter,
        algorithm,
    ):
        """Observed-versus-predicted plot using evaluation predictions."""
        required = {"Pheno_Value", "Mean_Predicted_Value"}

        if not required.issubset(df.columns):
            raise ValueError(
                "DataFrame must contain Pheno_Value and Mean_Predicted_Value."
            )

        plot_df = df[
            ["Pheno_Value", "Mean_Predicted_Value"]
        ].replace([np.inf, -np.inf], np.nan).dropna()

        if len(plot_df) < 2:
            raise ValueError("At least two valid observations are required for plotting.")

        observed = plot_df["Pheno_Value"].to_numpy(dtype=float)
        predicted = plot_df["Mean_Predicted_Value"].to_numpy(dtype=float)

        metrics = self._calculate_metrics(
            observed,
            predicted,
        )

        fig, ax = plt.subplots(figsize=(10, 6))
        ax.scatter(observed, predicted)

        if np.std(observed) > 0.0:
            slope, intercept = np.polyfit(
                observed,
                predicted,
                deg=1,
            )

            x_line = np.linspace(
                observed.min(),
                observed.max(),
                100,
            )

            ax.plot(
                x_line,
                intercept + slope * x_line,
            )

        minimum = min(
            float(np.min(observed)),
            float(np.min(predicted)),
        )
        maximum = max(
            float(np.max(observed)),
            float(np.max(predicted)),
        )

        ax.plot(
            [minimum, maximum],
            [minimum, maximum],
            linestyle="--",
        )

        algorithm_label = str(algorithm).replace(" (AI)", "")

        ax.set_title(
            f"Observed vs Predicted ({algorithm_label})\n"
            f"Pearson r={metrics['Pearson_r']:.3f}, "
            f"R²={metrics['R2']:.3f}, "
            f"RMSE={metrics['RMSE']:.3f}, "
            f"MAE={metrics['MAE']:.3f}"
        )

        ax.set_xlabel("Observed phenotype")
        ax.set_ylabel("Out-of-fold predicted phenotype")

        fig.tight_layout()
        fig.savefig(gp_plot_name_scatter)
        fig.savefig(
            gp_plot_name_scatter.replace(
                "GP_scatter_plot",
                "GP_scatter_plot_high",
            ),
            dpi=300,
        )
        plt.close(fig)