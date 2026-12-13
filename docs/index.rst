.. _orthosnap:

.. rst-class:: docs-home

Find single-copy orthologs in gene family trees
===============================================

.. container:: docs-intro

   OrthoSNAP splits and prunes larger gene families to identify
   single-copy orthologous subgroups (SNAP-OGs) for phylogenomics.

   .. container:: docs-home-actions

      :doc:`Browse the usage guide <usage/index>`

Quick Start
-----------

OrthoSNAP supports Python 3.12–3.15. In an active virtual environment,
install the package and display the command-line help.

.. container:: docs-first-command

   .. code-block:: shell

      python -m pip install orthosnap
      orthosnap -h

See the :doc:`installation guide <install/index>` for virtual environments,
conda, and source installs.

Explore the docs
----------------

.. container:: docs-paths

   :doc:`Follow the tutorial <tutorial/index>`
      Explore the example dataset and its results.

   :doc:`Look up options <usage/index>`
      Find the command reference and descriptions of output files.

   :doc:`Get help <faq/index>`
      Read answers to common questions about OrthoSNAP.

Citation
--------

Steenwyk et al. (2022). *OrthoSNAP: A tree splitting and pruning algorithm for retrieving single-copy orthologs from gene family trees*.
PLOS Biology. `doi:10.1371/journal.pbio.3001827 <https://doi.org/10.1371/journal.pbio.3001827>`_.

The documentation covers OrthoSNAP |release|. Report the version you used.
`Download citation metadata (CFF) <https://jlsteenwyk.com/orthosnap/CITATION.cff>`__
or :doc:`compare related tools and their papers <other_software/index>`.

.. toctree::
   :caption: Get started
   :hidden:

   install/index
   tutorial/index

.. toctree::
   :caption: Reference
   :hidden:

   Usage guide <usage/index>
   FAQ <faq/index>

.. toctree::
   :caption: Project
   :hidden:

   about/index
   Release notes <change_log/index>
   Compare tools <other_software/index>
