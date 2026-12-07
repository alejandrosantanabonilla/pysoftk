.. include:: /include/links.rst

.. _faq:

==========================
Frequently Asked Questions
==========================


How should I cite PySoftK_?
----------------------------

If you find PySoftK_ useful in your research please cite the following articles:

1. Pyso_ : Modular Software for Generating and Modeling Diverse Polymer Databases.
2. Pyso1_ : Automated Analysis of Soft Matter Interfaces, Interactions, and Self-Assembly with PySoftK.
3. Pyso2_: Conformational Heterogeneity and Interchain Percolation Revealed in an Amorphous Conjugated Polymer.


Known problems
---------------

PySoftK_ declares PySCF-semiempirical_ as an installation dependency in
``pyproject.toml``. If you have trouble using the semiempirical methods on
macOS, reinstall the packages as described in PySCF-install_ after installing
PySoftK_. The **pyscf[geomopt]** extension also needs to be installed.

