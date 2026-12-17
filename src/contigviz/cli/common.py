import logging
from pathlib import Path


def setup_logging(log_file: Path) -> None:
    """
    Log the messages of the running command and contigviz to the console (INFO and up) and to a file (everything). Other packages, such as matplotlib, only log their warnings.
    Args:
        log_file (Path): The file to append the log to.
    """
    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(logging.Formatter("%(message)s"))
    file_handler = logging.FileHandler(log_file, mode="a")
    file_handler.setFormatter(logging.Formatter("[%(asctime)s] %(levelname)-8s %(name)s: %(message)s", datefmt="%Y-%m-%d %H:%M:%S"))
    logging.basicConfig(level=logging.WARNING, handlers=[console_handler, file_handler])
    # The commands log as contigviz.cli.<command>, or as __main__ when a file is run directly.
    for name in ("__main__", "contigviz"):
        logging.getLogger(name).setLevel(logging.DEBUG)
