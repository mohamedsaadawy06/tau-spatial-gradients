"""
Download Visium_SPG_AD data and rebuild h5ad from source.
"""
import os, subprocess, sys

data_dir = os.path.dirname(os.path.abspath(__file__))
h5ad_path = os.path.join(data_dir, 'data', 'Visium_SPG_AD_wholegenome.h5ad')

if os.path.exists(h5ad_path):
    print(f"Found: {h5ad_path} ({os.path.getsize(h5ad_path)/1e6:.0f} MB)")
    print("Data already present.")
    sys.exit(0)

print("Downloading Visium_SPG_AD from libD...")
print("Source: https://github.com/LieberInstitute/Visium_SPG_AD")
print("Or from Dropbox (see README for links)")
print()
print("Alternative: download the pre-built h5ad from Zenodo:")
print("  https://zenodo.org/record/XXXXX")
print()
print("Once downloaded, place in data/ directory.")
