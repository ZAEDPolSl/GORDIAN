import argparse
import logging
from gordian.config.config_loader import Config
from gordian.data import loader
from gordian.io.validator import DataFormatChecker
from gordian.config.logging_config import setup_logger

setup_logger('validator', 'gordian_validation.log', logging.INFO)
logger = logging.getLogger('validator')

def main():
    parser = argparse.ArgumentParser(description="Annotate input variants with CADD, GnomAD, AlphaMissense or LCR info.")
    parser.add_argument("-i", "--input", required=True, 
                        help="Path to input file with variants.")
    parser.add_argument("-c", "--config", required=True, 
                        help="Path to YAML config file.")
    
    args = parser.parse_args()

    cfg = Config(args.config)
    logger.info('[✓] Configuration file loaded.')
    
    gloader = loader.GordianDataLoader(cfg)
    df = gloader.load_input_file(args.input)
    logger.info(f"[✓] Input data loaded.")
    
    checker = DataFormatChecker(df, cfg)
    checker.run_validation()
    

if __name__ == "__main__":
    main()