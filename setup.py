#!/usr/bin/env python
"""
setup.py — EukBin installation script
"""

from setuptools import setup, find_packages
from pathlib import Path

# Read long description from README
readme_file = Path(__file__).parent / "README.md"
long_description = readme_file.read_text(encoding="utf-8") if readme_file.exists() else ""

# Read version from __init__.py
version = "0.1.0"

setup(
    name="eukbin",
    version=version,
    description="BUSCO-guided binning tool for eukaryotic metagenomes",
    long_description=long_description,
    long_description_content_type="text/markdown",
    author="EukBin Contributors",
    author_email="your.email@example.com",
    url="https://github.com/yourusername/eukbin",
    license="MIT",

    # Package configuration
    packages=find_packages(exclude=["tests", "tests.*", "docs"]),
    include_package_data=True,
    zip_safe=False,

    # Python version requirement
    python_requires=">=3.8",

    # Core dependencies
    install_requires=[
        "numpy>=1.20.0",
        "pandas>=1.3.0",
        "scipy>=1.7.0",
        "scikit-learn>=1.0.0",
        "torch>=2.0.0",
        "biopython>=1.79",
    ],

    # Optional dependencies
    extras_require={
        "dev": [
            "pytest>=7.0.0",
            "pytest-cov>=3.0.0",
            "black>=22.0.0",
            "flake8>=4.0.0",
            "mypy>=0.950",
            "pre-commit>=2.20.0",
        ],
        "docs": [
            "sphinx>=4.5.0",
            "sphinx-rtd-theme>=1.0.0",
        ],
    },

    # Entry points for command-line scripts
    entry_points={
        "console_scripts": [
            "eukbin=eukbin.__main__:main",
        ],
    },

    # Classifiers
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Operating System :: OS Independent",
    ],

    # Keywords
    keywords=[
        "metagenomics",
        "binning",
        "eukaryotes",
        "BUSCO",
        "deep-learning",
        "VAE",
        "bioinformatics",
    ],

    # Project URLs
    project_urls={
        "Bug Reports": "https://github.com/yourusername/eukbin/issues",
        "Source": "https://github.com/yourusername/eukbin",
        "Documentation": "https://github.com/yourusername/eukbin/blob/main/README.md",
    },
)
