:orphan:

DeerLab Version 1.2
========================

DeerLab version 1.2 brings a number of new features and improvements to the library. The most significant changes include:

- **Background model support in fit results**: When fitting a dipolar signal model that includes a background component, the fit results now include the evaluated background signal and its uncertainty. This allows users to easily access and analyze the background contribution to their fitted models.
- **Saving and Loading of Fit Results**: The fit results can now be saved to and loaded from disk, allowing users to preserve their fitting outcomes and share them with others.

The following sections provide more details on these new features and how to use them effectively in your analysis.


Background Model Support in Fit Results
---------------------------------------

.. TODO: describe FitResult.bg and FitResult.bgUncert, and dipolarbackgroundmodel.


Saving and Loading of Fit Results
----------------------------------

.. TODO: describe dl.save and dl.load for FitResult and UQResult objects.
