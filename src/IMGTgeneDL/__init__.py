from importlib.metadata import version, PackageNotFoundError

# Whole-package versioning
try:
    __version__ = version('IMGTgeneDL')
except PackageNotFoundError:
    __version__ = "unknown"
