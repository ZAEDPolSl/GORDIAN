import argparse
import logging
from pathlib import Path
from gordian_scoring.config.config_loader import Config
from gordian_scoring.data import loader
from gordian_scoring.io.validator import DataFormatChecker
from gordian_scoring.config.logging_config import (
    setup_logger, build_logs_dir, build_run_timestamp,
    build_log_path
)

logger = logging.getLogger('validator')


def build_report_path(input_path: str, logs_dir: Path, timestamp: str):
    """Builds a timestamped validation report path inside logs directory."""
    input_stem = Path(input_path).stem
    logs_dir.mkdir(parents=True, exist_ok=True)
    return logs_dir / f"{input_stem}_gordian_validation_{timestamp}.txt"


def main():
    parser = argparse.ArgumentParser(description="Validate data to check correctness before running GORDIAN scoring.")
    parser.add_argument("-i", "--input", required=True, 
                        help="Path to input file with variants.")
    parser.add_argument("-c", "--config", required=True, 
                        help="Path to YAML config file.")
    parser.add_argument("-o", "--output", required=False,
                        help="Path to output folder for validation report.")
    
    args = parser.parse_args()
    logs_dir = build_logs_dir(args.input, args.output)
    timestamp = build_run_timestamp()
    setup_logger('validator', build_log_path(logs_dir, 'gordian_validation.log', timestamp), logging.INFO)

    cfg = Config(args.config)
    logger.info('[✓] Configuration file loaded.')
    
    gloader = loader.GordianDataLoader(cfg)
    df = gloader.load_input_file(args.input)
    logger.info(f"[✓] Input data loaded.")
    
    checker = DataFormatChecker(df, cfg)
    report_path = build_report_path(args.input, logs_dir, timestamp)
    checker.run_validation(report_path=report_path)
    

if __name__ == "__main__":
    main()
