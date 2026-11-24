import os
import pandas as pd
import warnings


def save_dataframe(df: pd.DataFrame, input_filename: str, 
                   dest: str = None, output_filename: str = None,
                   prefix: str = None, index=False):
    """Saves preprocessed/annotated data to file.

    Args:
        df (pd.DataFrame): data to save
        input_filename (str): path to the input original file
        dest (str, optional): path to destination directory. Defaults to None.
        output_filename (str, optional): name for the output file. Defaults to None.
    """    
    
    # If filename is empty
    if not output_filename:
        base_filename, input_ext = os.path.splitext(os.path.basename(input_filename))
        output_filename = base_filename + '_' + prefix + input_ext
    
    # Check if output_file has extension
    base_filename, ext = os.path.splitext(output_filename)
    
    # If no extension, default is .txt
    if not ext:
        ext = '.txt'
        output_filename = output_filename+ext
    
    # If extension, then should be .csv, .tsv or .txt
    if ext not in ['.csv', '.tsv', '.txt']:
        output_filename = output_filename+'.txt'
        warnings.warn("[!] File extension must be one of .csv, .tsv, or .txt !!! Changing to .txt")

    # Check if dest is defined and is directory
    if dest:
        dest = os.path.splitext(dest)[0]
        os.makedirs(dest, exist_ok=True)
        file_path = os.path.join(dest, output_filename)
    else:
        # If not defined, save file in the same folder as input_file
        input_dir = os.path.dirname(input_filename)
        file_path = os.path.join(input_dir, output_filename)
 
    # Save data 
    if ext == '.csv':
        df.to_csv(file_path, index=index)  # Save as CSV
    elif ext == '.tsv':
        df.to_csv(file_path, sep='\t', index=index)  # Save as TSV
    else:
        df.to_csv(file_path, sep='\t', index=index)  # Save as TXT
