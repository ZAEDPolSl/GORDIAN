import logging
import os
from datetime import datetime
from logging.handlers import RotatingFileHandler
from pathlib import Path

import yaml


def setup_logger(logger_name, log_file, level=logging.INFO):

    logger = logging.getLogger(logger_name)
    logger.setLevel(level)
    log_file = Path(log_file)
    log_file.parent.mkdir(parents=True, exist_ok=True)

    for handler in list(logger.handlers):
        if isinstance(handler, logging.FileHandler):
            logger.removeHandler(handler)
            handler.close()

    file_handler = RotatingFileHandler(log_file, maxBytes=1048576, backupCount=3)
    file_handler.setLevel(level)

    formatter = logging.Formatter("%(asctime)s [%(name)s] %(levelname)s: %(message)s")
    file_handler.setFormatter(formatter)

    console_handler = logging.StreamHandler()
    console_handler.setLevel(level)
    console_handler.setFormatter(formatter)

    logger.addHandler(file_handler)

    has_console_handler = any(type(handler) is logging.StreamHandler for handler in logger.handlers)
    if not has_console_handler:
        logger.addHandler(console_handler)

    logger.propagate = False
    return logger


def build_logs_dir(input_path: str, output_dir: str | None = None, logs_folder: str = "logs"):
    """Builds the logs directory inside the selected output folder."""
    if output_dir:
        base_dir = Path(os.path.splitext(output_dir)[0])
    else:
        base_dir = Path(input_path).parent

    logs_dir = base_dir / logs_folder
    logs_dir.mkdir(parents=True, exist_ok=True)
    return logs_dir


def build_run_timestamp():
    """Builds a timestamp used in per-run log file names."""
    return datetime.now().strftime("%Y%m%d_%H%M%S")


def build_log_path(logs_dir: Path, log_name: str, timestamp: str):
    """Builds a timestamped log file path."""
    log_name = Path(log_name)
    return logs_dir / f"{log_name.stem}_{timestamp}{log_name.suffix}"


def save_config_snapshot(config, logs_dir: Path, command_name: str, timestamp: str):
    """Saves the config used for a given run inside logs directory."""
    logs_dir.mkdir(parents=True, exist_ok=True)
    path = logs_dir / f"{command_name}_config_{timestamp}.yaml"
    with open(path, "w") as f:
        yaml.safe_dump(config.to_dict(), f, sort_keys=False)
    return path
