"""Allow the package to run with python -m telotale.analysis.nanotel."""
import sys

from telotale.analysis.nanotel.nanotel import main

if __name__ == "__main__":
    sys.exit(main())
