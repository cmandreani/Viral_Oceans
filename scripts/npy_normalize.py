import numpy as np
import argparse
import warnings
import os

np.seterr(divide='ignore', invalid='ignore') # to silence np warning of divide by zero as this is already handled in aux_normalized

parser = argparse.ArgumentParser()
parser.add_argument('aux_file')
parser.add_argument('--normalize_with', '-n', required=True)
parser.add_argument('--outfile', '-o', required=True)

args = parser.parse_args()

subdir = os.path.dirname(args.aux_file)

def warn_with_filename(message, category, filename, lineno, file=None, line=None):
    print(f"WARNING in {subdir}: {message}")

warnings.showwarning = warn_with_filename

aux = np.load(args.aux_file)
growth = np.load(args.normalize_with)

aux_normalized = np.where(growth != 0, aux / growth, 0)

np.save(args.outfile, aux_normalized)
