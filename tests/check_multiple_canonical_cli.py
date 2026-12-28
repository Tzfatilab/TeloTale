"""Multiple canonical motifs: worker CLI, KM, Full/Summary and report import."""
import sys
from pathlib import Path
from tests.check_tvr_cli import main
if __name__ == '__main__':
    main(include_km=True, canonical='CCCTAA TTAGGG')
