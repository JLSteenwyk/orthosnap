Installation
============

1. Install with pip
^^^^^^^^^^^^^^^^^^^

We recommend using a virtual environment.

.. code-block:: shell

   python -m venv .venv
   source .venv/bin/activate
   pip install orthosnap

Deactivate when finished:

.. code-block:: shell

   deactivate

2. Install in a conda environment
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Create an environment with Python 3.12 or newer and install orthosnap with pip:

.. code-block:: shell

   conda create -n orthosnap python=3.12
   conda activate orthosnap
   pip install orthosnap

3. Install from source
^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: shell

   git clone https://github.com/JLSteenwyk/orthosnap.git
   cd orthosnap
   python -m venv .venv
   source .venv/bin/activate
   make install

4. Show CLI help
^^^^^^^^^^^^^^^^

.. code-block:: shell

   orthosnap -h
