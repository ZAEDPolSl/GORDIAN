import argparse
import logging
from gordian.config.config_loader import Config
from gordian.data import loader, saver
from gordian.annotations.cadd_annotator import annotate_with_cadd
from gordian.annotations.alphamissense_annotator import annotate_with_alphamissense
from gordian.annotations.gnomad_annotator import annotate_with_gnomad
from gordian.annotations.lcr_annotator import annotate_snp_in_lcr, load_lcr_tree
from gordian.resources.manager import ResourceManager
from gordian.config.logging_config import setup_logger

setup_logger('annotator', 'gordian_annotation.log', logging.INFO)
logger = logging.getLogger('annotator')


def main():
    parser = argparse.ArgumentParser(description="Annotate input variants with CADD, GnomAD, AlphaMissense or LCR info.")
    parser.add_argument("-i", "--input", required=True, 
                        help="Path to input file with variants.")
    parser.add_argument("-c", "--config", required=True, 
                        help="Path to YAML config file.")
    parser.add_argument("--cadd", required=False, 
                        help="Annotate file with CADD Phred scores.", 
                        default=False, action='store_true')
    parser.add_argument("--alphamissense", required=False, 
                        help="Annotate file with AlphaMissense scores.", 
                        default=False, action='store_true')
    parser.add_argument("--gnomad", required=False, 
                        help="Annotate file with GnomAD allele frequencies.", 
                        default=False, action='store_true')
    parser.add_argument("--lcr", required=False, 
                        help="Annotate file with with info whether SNP is inside low complexity region.", 
                        default=False, action='store_true')
    parser.add_argument("-o", "--output", required=False, help="Path to the output folder.")
    parser.add_argument("-f", "--output_filename", required=False, 
                        help="Name for the output file with or without extension (then same as input).")
    parser.add_argument("-p", "--populations", nargs='+', required=False, 
                        choices=["AF_nfe", "AF_fin", "AF_uk", "AF_us", "AF_de"],
                        default=["AF_nfe", "AF_fin"],  
                        help="List of GnomAD populations to select from. Separate multiple populations with spaces.")
                        

    args = parser.parse_args()

    cfg = Config(args.config)
    logger.info('[✓] Configuration file loaded.')
    gloader = loader.GordianDataLoader(cfg)
    df = gloader.load_input_file(args.input)
    logger.info(f"[✓] Input data loaded.")

    chrom_col = cfg["chromosome"]
    pos_col = cfg["position"]
    ref_col = cfg["ref_allele"]
    alt_col = cfg["alt_allele"]
    
    manager = ResourceManager(cfg)
    
    if args.cadd:
        try:
            logger.info('Loading source files for CADD annotations.')
            cadd_path = manager.get_path('cadd_file')
            df = annotate_with_cadd(df, cadd_path, chrom_col, 
                                    pos_col, ref_col, alt_col)
        except Exception as e:
            logger.error(f"Error during annotating with CADD: {e}")
            logger.warning("Skipping CADD annotations. Double-check the paths in config.yaml.")
            
    if args.alphamissense:
        try:
            logger.info('Loading source files for AlphaMissense annotations.')
            alphamissense_path = manager.get_path('alphamissense_file')
            df = annotate_with_alphamissense(df, alphamissense_path, 
                                             chrom_col, pos_col, ref_col, alt_col)
        except Exception as e:
            logger.error(f"Error during annotating with AlphaMissense: {e}")
            logger.warning("Skipping AlphaMissense annotations. Double-check the paths in config.yaml.")
            
    if args.gnomad:
        try:
            logger.info('Loading source files for GnomAD annotations.')
            gnomad_dir = manager.get_path('gnomad_dir')
            df = annotate_with_gnomad(df, gnomad_dir, chrom_col, pos_col, 
                                      ref_col, alt_col, populations=args.populations)
        except Exception as e:
            logger.error(f"Error during annotating with GnomAD: {e}")
            logger.warning("Skipping GnomAD annotations. Double-check the paths in config.yaml.")
              
    if args.lcr:
        try:
            logger.info('Loading source files for LCR-based annotations.')
            lcr_tree_file = manager.get_path('lcr_tree_file')
            lcr_tree = load_lcr_tree(lcr_tree_file)
            df = annotate_snp_in_lcr(df, lcr_tree, chrom_col, pos_col)
        except Exception as e:
            logger.error(f"Error during annotating SNPs in LCR: {e}")
            logger.warning("Skipping LCR-based annotations. Double-check the paths in config.yaml.")

    saver.save_dataframe(df, args.input, args.output, args.output_filename, 
                         prefix='annotated')
    logger.info("[✓] Data annotated successfully.")


if __name__ == "__main__":
    main()
