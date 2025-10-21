import logging
from logging.handlers import RotatingFileHandler

def setup_logger(logger_name, log_file, level=logging.DEBUG):

    logger = logging.getLogger(logger_name)
    logger.setLevel(level)

    file_handler = RotatingFileHandler(log_file, maxBytes=1048576, backupCount=3)
    file_handler.setLevel(level)

    formatter = logging.Formatter("%(asctime)s [%(name)s] %(levelname)s: %(message)s")
    file_handler.setFormatter(formatter)

    console_handler = logging.StreamHandler()
    console_handler.setLevel(level)
    console_handler.setFormatter(formatter)

    if not logger.handlers:
        logger.addHandler(file_handler)
        logger.addHandler(console_handler)

    logger.propagate = False
