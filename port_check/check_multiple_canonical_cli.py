"""Multiple canonical motifs: worker CLI, KM, Full/Summary and report import."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from port_check.check_tvr_cli import main
if __name__ == '__main__':
    main(include_km=True, canonical='CCCTAA TTAGGG')
