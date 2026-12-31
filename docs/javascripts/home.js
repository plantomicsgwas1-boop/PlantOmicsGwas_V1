/* PlantOmicsGWAS home page: animated hero, counters, workflow explorer, start chooser. */
(function () {
  "use strict";

  var reduceMotion = window.matchMedia &&
    window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  var timers = [];
  function later(fn, ms) { var t = setTimeout(fn, ms); timers.push(t); return t; }
  function clearTimers() { timers.forEach(clearTimeout); timers = []; }
  function esc(s) {
    return String(s).replace(/[&<>"]/g, function (c) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c];
    });
  }

  /* ---------- Copy buttons ---------- */
  function copyText(text, btn) {
    function done() {
      var old = btn.textContent;
      btn.textContent = "Copied";
      btn.classList.add("is-done");
      setTimeout(function () { btn.textContent = old; btn.classList.remove("is-done"); }, 1400);
    }
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(done, done);
    } else { done(); }
  }
  function bindCopy(root) {
    root.querySelectorAll("[data-copy]").forEach(function (b) {
      if (b.dataset.bound) return;
      b.dataset.bound = "1";
      b.addEventListener("click", function () { copyText(b.getAttribute("data-copy"), b); });
    });
  }

  /* ---------- Animated Manhattan plot ---------- */
  function manhattan(canvas) {
    var ctx = canvas.getContext("2d");
    var dpr = window.devicePixelRatio || 1;
    var w, h, pts = [], start = null, raf;
    var rnd = (function (seed) { return function () { seed = (seed * 16807) % 2147483647; return (seed - 1) / 2147483646; }; })(7);

    function build() {
      pts = [];
      var nChr = 5, perChr = 260;
      for (var c = 0; c < nChr; c++) {
        for (var i = 0; i < perChr; i++) {
          var x = (c + (i + 0.5) / perChr) / nChr;
          var y = -Math.log10(rnd() + 1e-9) * 0.9;
          if (c === 2) {                       // main peak (centre of the plot)
            var d = Math.abs(i - 130) / 6;
            y = Math.max(y, 8.5 * Math.exp(-d * d / 2) + rnd() * 0.8);
          }
          if (c === 4) {                       // a smaller one on the right
            var d2 = Math.abs(i - 60) / 5;
            y = Math.max(y, 4.2 * Math.exp(-d2 * d2 / 2) + rnd() * 0.6);
          }
          pts.push({ x: x, y: y, c: c, delay: rnd() * 900 + c * 180 });
        }
      }
    }
    function size() {
      var r = canvas.getBoundingClientRect();
      w = r.width; h = r.height;
      canvas.width = w * dpr; canvas.height = h * dpr;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    }
    function draw(ts) {
      if (start === null) start = ts;
      var t = reduceMotion ? 1e9 : ts - start;
      ctx.clearRect(0, 0, w, h);
      var base = h * 0.94, scale = (h * 0.8) / 9;
      var thr = base - 7.3 * scale;
      ctx.strokeStyle = "rgba(255,255,255,0.35)";
      ctx.setLineDash([6, 6]);
      ctx.beginPath(); ctx.moveTo(0, thr); ctx.lineTo(w, thr); ctx.stroke();
      ctx.setLineDash([]);
      var pulse = 0.5 + 0.5 * Math.sin(t / 450);
      for (var i = 0; i < pts.length; i++) {
        var p = pts[i];
        var k = Math.min(1, Math.max(0, (t - p.delay) / 700));
        if (k <= 0) continue;
        var e = 1 - Math.pow(1 - k, 3);
        var y = base - p.y * scale * e;
        var hit = p.y > 7.3;
        ctx.fillStyle = hit
          ? "rgba(255,235,120," + (0.75 + 0.25 * pulse) + ")"
          : (p.c % 2 ? "rgba(200,255,210,0.55)" : "rgba(255,255,255,0.4)");
        ctx.beginPath();
        ctx.arc(p.x * w, y, hit ? 2.6 + pulse * 1.2 : 1.6, 0, Math.PI * 2);
        ctx.fill();
      }
      raf = requestAnimationFrame(draw);
    }
    build(); size();
    window.addEventListener("resize", size);
    raf = requestAnimationFrame(draw);
    return function () { cancelAnimationFrame(raf); window.removeEventListener("resize", size); };
  }

  /* ---------- Typing terminal ---------- */
  var SCRIPT = [
    { t: "cmd", s: "plantomicsgwas gwas --bed plink/ft10 --pheno ft10.txt \\\n    --algo FaST-LMM --gtf TAIR10.gff3 --out results/" },
    { t: "out", s: "Samples: 1,003   Markers: 359,607" },
    { t: "out", s: "Kinship: VanRaden (2008), genome-wide" },
    { t: "out", s: "Fitting mixed model ......................... done" },
    { t: "ok",  s: "λGC = 0.973   (well calibrated)" },
    { t: "ok",  s: "Lead locus: Chr5:3,178,231  →  FLC" },
    { t: "out", s: "Wrote gwas_results.csv, Manhattan and QQ plots, loci and candidate genes" },
    { t: "ok",  s: "✓ GWAS (FaST-LMM) complete in 1.5 min" }
  ];
  function terminal(pre) {
    var stopped = false;
    function line(cls, text) {
      var span = document.createElement("span");
      span.className = "l-" + cls;
      pre.appendChild(span);
      return span;
    }
    function run() {
      if (stopped) return;
      pre.innerHTML = "";
      var i = 0;
      function next() {
        if (stopped) return;
        if (i >= SCRIPT.length) { later(run, 5000); return; }
        var item = SCRIPT[i++];
        if (item.t === "cmd") {
          var span = line("cmd");
          var j = 0, text = item.s;
          (function type() {
            if (stopped) return;
            span.textContent = text.slice(0, ++j);
            if (j < text.length) later(type, reduceMotion ? 0 : 22);
            else { pre.appendChild(document.createTextNode("\n")); later(next, 500); }
          })();
        } else {
          var s = line(item.t);
          s.textContent = item.s;
          pre.appendChild(document.createTextNode("\n"));
          later(next, reduceMotion ? 0 : (item.t === "ok" ? 520 : 380));
        }
      }
      next();
    }
    run();
    return function () { stopped = true; };
  }

  /* ---------- Count-up statistics ---------- */
  function counters(root) {
    var els = root.querySelectorAll("[data-count]");
    function animate(el) {
      var target = parseFloat(el.dataset.count), dec = parseInt(el.dataset.decimals || "0", 10);
      var pre = el.dataset.prefix || "", t0 = null, dur = reduceMotion ? 1 : 1400;
      function step(ts) {
        if (t0 === null) t0 = ts;
        var k = Math.min(1, (ts - t0) / dur), e = 1 - Math.pow(1 - k, 3);
        el.textContent = pre + (target * e).toFixed(dec);
        if (k < 1) requestAnimationFrame(step);
      }
      requestAnimationFrame(step);
    }
    if (!("IntersectionObserver" in window)) { els.forEach(animate); return; }
    var io = new IntersectionObserver(function (entries) {
      entries.forEach(function (en) {
        if (en.isIntersecting) { animate(en.target); io.unobserve(en.target); }
      });
    }, { threshold: 0.4 });
    els.forEach(function (el) { io.observe(el); });
  }

  /* ---------- Workflow explorer ---------- */
  var STEPS = [
    { icon: "🧬", name: "Reads to VCF", text: "Align the reads of every sample to the reference genome, then call variants in all samples together. The result is one VCF with a genotype for every sample at every variable site.",
      cmd: "plantomicsgwas align --ref genome.fa --reads S01_R1.fq.gz S01_R2.fq.gz --out bam/ --prefix S01\nplantomicsgwas call --ref genome.fa --bams bam/*.sm.dedup.bam --out vcf/cohort",
      link: "guide/reads-to-vcf/", out: ["BAM per sample", "one multi-sample VCF", "coverage statistics"] },
    { icon: "🔍", name: "Quality control", text: "Look at missing data, read depth and genotype quality, remove weak sites, and blank out genotypes with too few reads.",
      cmd: "plantomicsgwas vcf-qc --vcf vcf/cohort.vcf.gz\nplantomicsgwas vcf-prep --vcf vcf/cohort.vcf.gz --min-qual 30 --min-gt-dp 5 --min-gt-gq 20 --out vcf/clean",
      link: "guide/vcf-qc/", out: ["quality report", "clean VCF"] },
    { icon: "🧮", name: "PLINK files", text: "Convert the clean VCF into PLINK files, keeping common markers with few missing genotypes. These files feed GWAS and prediction.",
      cmd: "plantomicsgwas vcf2bed --vcf vcf/clean.vcf.gz --maf 0.05 --geno 0.10 --out plink/cohort",
      link: "guide/vcf-qc/#step-3-convert-to-plink", out: [".bed / .bim / .fam"] },
    { icon: "📈", name: "GWAS", text: "Test every marker for association with your trait. The default mixed model corrects for relatedness with a VanRaden kinship matrix.",
      cmd: "plantomicsgwas gwas --bed plink/cohort --pheno pheno.txt --algo FaST-LMM --out results/gwas",
      link: "guide/gwas/", out: ["gwas_results.csv", "Manhattan plot", "QQ plot", "λGC"] },
    { icon: "📍", name: "Loci and genes", text: "Group significant markers into loci using LD, and list the genes in and near each locus: your candidate genes.",
      cmd: "plantomicsgwas peaks --gwas-csv results/gwas/gwas_results.csv --bed plink/cohort --gtf genes.gff3 --out results/loci/trait",
      link: "guide/loci-genes/", out: ["loci table", "candidate genes per locus"] },
    { icon: "🌱", name: "Genomic prediction", text: "Predict breeding values from genotypes with GBLUP or machine learning, and measure accuracy by cross-validation. Lines without phenotypes get predictions too.",
      cmd: "plantomicsgwas predict --bed plink/cohort --pheno pheno.txt --model GBLUP --test-size 0.2 --models 5 --out results/gp",
      link: "guide/prediction/", out: ["predicted breeding values", "accuracy (Pearson r)", "plots"] },
    { icon: "🕸️", name: "Pangenome", text: "Test SNPs, indels, structural variants and gene presence/absence from a pangenome graph in one mixed model.",
      cmd: "plantomicsgwas-compute run --config pangenome.yaml",
      link: "guide/pangenome/", out: ["allele-level markers", "joint results per marker and site", "λGC per marker type"] }
  ];
  function explorer(root) {
    var tabs = root.querySelector(".pog-steps"), panel = root.querySelector(".pog-panel");
    var current = 0, auto = true;
    tabs.innerHTML = STEPS.map(function (s, i) {
      return '<button class="pog-step" role="tab" data-i="' + i + '"><span class="pog-step__n">' + (i + 1) +
        '</span><span class="pog-step__icon">' + s.icon + '</span><span class="pog-step__name">' + esc(s.name) + "</span></button>";
    }).join("");
    function show(i) {
      current = i;
      tabs.querySelectorAll(".pog-step").forEach(function (b, k) {
        b.classList.toggle("is-active", k === i);
        b.setAttribute("aria-selected", k === i ? "true" : "false");
      });
      var s = STEPS[i];
      panel.classList.remove("is-in"); void panel.offsetWidth; panel.classList.add("is-in");
      panel.innerHTML =
        '<div class="pog-panel__head"><span class="pog-panel__icon">' + s.icon + "</span><h3>" + esc(s.name) + "</h3></div>" +
        "<p>" + esc(s.text) + "</p>" +
        '<div class="pog-cmd"><pre><code>' + esc(s.cmd) + '</code></pre><button class="pog-copy" data-copy="' + esc(s.cmd) + '">Copy</button></div>' +
        '<div class="pog-out"><b>You get</b>' + (s.out || []).map(function (o) { return "<span>" + esc(o) + "</span>"; }).join("") + "</div>" +
        '<a class="pog-more" href="' + s.link + '">Read the guide →</a>';
      bindCopy(panel);
    }
    tabs.addEventListener("click", function (e) {
      var b = e.target.closest(".pog-step"); if (!b) return;
      auto = false; show(parseInt(b.dataset.i, 10));
    });
    show(0);
    (function cycle() {
      later(function () { if (auto) { show((current + 1) % STEPS.length); cycle(); } }, 4200);
    })();
  }

  /* ---------- Start chooser ---------- */
  var STARTS = [
    { key: "reads", icon: "🧬", label: "Raw reads (FASTQ)", path: [["Install", "installation/"], ["Reads to VCF", "guide/reads-to-vcf/"], ["Quality control", "guide/vcf-qc/"], ["GWAS", "guide/gwas/"], ["Loci and genes", "guide/loci-genes/"]] },
    { key: "vcf", icon: "📄", label: "A VCF file", path: [["Install", "installation/"], ["Quality control", "guide/vcf-qc/"], ["GWAS", "guide/gwas/"], ["Loci and genes", "guide/loci-genes/"]] },
    { key: "plink", icon: "🧮", label: "PLINK files", path: [["Install", "installation/"], ["GWAS", "guide/gwas/"], ["Genomic prediction", "guide/prediction/"]] },
    { key: "pan", icon: "🕸️", label: "Assemblies or a graph VCF", path: [["Install", "installation/"], ["Pangenome association", "guide/pangenome/"], ["Loci and genes", "guide/loci-genes/"]] },
    { key: "hpc", icon: "🖥️", label: "Many samples / a cluster", path: [["Install on the cluster", "installation/#option-b-installer-script"], ["Configuration file", "guide/hpc/"], ["Submit the job", "guide/hpc/#3-submit"], ["Output files", "reference/outputs/"]] },
    { key: "new", icon: "✨", label: "Just trying it", path: [["Install", "installation/"], ["Quick start (5 minutes)", "quickstart/"], ["Benchmark", "benchmark/"]] }
  ];
  function chooser(root) {
    var box = root.querySelector(".pog-start__choices"), out = root.querySelector(".pog-start__path");
    box.innerHTML = STARTS.map(function (s, i) {
      return '<button class="pog-choice" data-i="' + i + '"><span>' + s.icon + "</span>" + esc(s.label) + "</button>";
    }).join("");
    function show(i) {
      box.querySelectorAll(".pog-choice").forEach(function (b, k) { b.classList.toggle("is-active", k === i); });
      out.innerHTML = '<ol class="pog-path">' + STARTS[i].path.map(function (p, k) {
        return '<li style="animation-delay:' + (k * 90) + 'ms"><a href="' + p[1] + '"><span>' + (k + 1) + "</span>" + esc(p[0]) + "</a></li>";
      }).join("") + "</ol>";
    }
    box.addEventListener("click", function (e) {
      var b = e.target.closest(".pog-choice"); if (b) show(parseInt(b.dataset.i, 10));
    });
    show(0);
  }

  /* ---------- Init (re-run on every instant page load) ---------- */
  var cleanup = [];
  function init() {
    cleanup.forEach(function (f) { f(); }); cleanup = []; clearTimers();
    var hero = document.querySelector(".pog-hero");
    if (!hero) return;
    var canvas = hero.querySelector(".pog-manhattan");
    if (canvas) cleanup.push(manhattan(canvas));
    var pre = hero.querySelector(".pog-terminal__body");
    if (pre) cleanup.push(terminal(pre));
    bindCopy(document);
    counters(document);
    var ex = document.querySelector(".pog-explorer"); if (ex) explorer(ex);
    var st = document.querySelector(".pog-start"); if (st) chooser(st);
  }
  if (window.document$ && window.document$.subscribe) {
    window.document$.subscribe(init);
  } else if (document.readyState !== "loading") {
    init();
  } else {
    document.addEventListener("DOMContentLoaded", init);
  }
})();