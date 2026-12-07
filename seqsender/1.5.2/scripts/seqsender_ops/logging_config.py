import logging
import sys
from pathlib import Path


def setup_logging(log_file: Path, mode: str = "w") -> None:
    """Logs to stderr and to log_file"""
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        handlers=[logging.StreamHandler(sys.stderr), logging.FileHandler(log_file, mode=mode)],
    )
