# Version comes from the installed package metadata (pyproject.toml), so the
# command line, the interface and the paper always report the same number.
try:
    from importlib.metadata import PackageNotFoundError, version

    __version__ = version("plantomicsgwas")
except PackageNotFoundError:  # running from a source tree that is not installed
    __version__ = "1.3.1"