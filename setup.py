from os import path
from setuptools import setup

from orthosnap.version import __version__

here = path.abspath(path.dirname(__file__))

with open(path.join(here, "README.md"), encoding="utf-8") as f:
    long_description = f.read()

CLASSIFIERS = [
    "Operating System :: OS Independent",
    "Intended Audience :: Science/Research",
    "Programming Language :: Python",
    "Programming Language :: Python :: 3.12",
    "Programming Language :: Python :: 3.13",
    "Programming Language :: Python :: 3.14",
    "Programming Language :: Python :: 3.15",
    "Topic :: Scientific/Engineering",
]

REQUIRES = [
    "biopython>=1.85",
    "numpy>=2.1",
    "tqdm>=4.66.1",
]

setup(
    name="orthosnap",
    description="OrthoSNAP splits and prunes gene family trees to identify single-copy orthologous subgroups (SNAP-OGs) for phylogenomics.",
    keywords=["orthology", "phylogenomics", "gene family trees", "single-copy orthologs"],
    project_urls={
        "Documentation": "https://jlsteenwyk.com/orthosnap/",
        "Issues": "https://github.com/JLSteenwyk/orthosnap/issues",
        "Publication": "https://doi.org/10.1371/journal.pbio.3001827",
    },
    long_description=long_description,
    long_description_content_type="text/markdown",
    author="Jacob L. Steenwyk",
    author_email="jlsteenwyk@gmail.com",
    url="https://github.com/jlsteenwyk/orthosnap",
    packages=["orthosnap"],
    classifiers=CLASSIFIERS,
    entry_points={"console_scripts": ["orthosnap = orthosnap.orthosnap:main"]},
    version=__version__,
    include_package_data=True,
    install_requires=REQUIRES,
    python_requires=">=3.12",
)

# push new version to pypi
# rm -rf dist
# python3 setup.py sdist bdist_wheel --universal
# twine upload dist/* -r pypi
