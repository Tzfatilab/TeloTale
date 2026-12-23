"""Allow the package to run with python -m dorado_workflow.nanotel_port."""
import sys

from .nanotel import main

if __name__ == "__main__":
    sys.exit(main())
