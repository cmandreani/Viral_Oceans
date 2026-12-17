import numpy as np
import argparse
import os

parser = argparse.ArgumentParser()
parser.add_argument('input_file')
parser.add_argument('--outfile', '-o', required=True)

args = parser.parse_args()

def pseudolog(x):
    """Pseudo-log that handles negative and positive values"""
    return np.arcsinh(x/2) / np.log(10)

data = np.load(args.input_file)
data_transformed = pseudolog(data)

np.save(args.outfile, data_transformed)
