"""KM + TVR/TSQ Full/Summary CLI, report import and aggregation smoke check."""
import sys
from pathlib import Path
from tests.check_tvr_cli import main
if __name__ == '__main__':
    main(include_km=True)
