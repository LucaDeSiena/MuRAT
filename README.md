MuRAT - Multi-Resolution seismic Attenuation Tomography
=======

![MuRAT is a code for attenuation, scattering and absorption tomography.](./img/muratlogo.jpg)

[![test](https://github.com/LucaDeSiena/MuRAT/actions/workflows/run_test.yml/badge.svg?branch=master)](https://github.com/LucaDeSiena/MuRAT/actions/workflows/run_test.yml)
[![GitHub release](https://img.shields.io/github/v/release/LucaDeSiena/MuRAT?include_prereleases)](https://github.com/LucaDeSiena/MuRAT/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.13996751.svg)](https://doi.org/10.5281/zenodo.13996751)
[![Citing Papers](https://img.shields.io/badge/citing_papers-OpenAlex-brightgreen)](https://openalex.org/works?filter=referenced_works:W2059002776|W2345084914&sort=publication_year:desc)
[![MIT License](https://img.shields.io/github/license/LucaDeSiena/MuRAT)](LICENSE.md)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2021b%2B-orange)](https://www.mathworks.com/products/matlab.html)
[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=LucaDeSiena/MuRAT)

MuRAT4.0 is a Matlab Package for seismic Attenuation, Scattering and Absorption Tomography using Body and Coda Waves at multiple frequencies.

MuRAT measures seismic attenuation, scattering, and absorption from passive and active data and models 3D variations of these parameters in space.

The group of active users (providing questions, feedback, and snippets of code) is the [Volcano Earth Imaging group](https://www.lucadesiena.com).

If you are looking for MuRAT3.0, the last stable release can be found at:

Luca De Siena et al. (2026). LucaDeSiena/MuRAT: Legacy MuRAT3.0 Code (v3.26.01.20). Zenodo. <https://doi.org/10.5281/zenodo.18314469>

*Documentation*
-------------

The file Documentation_MuRAT.pdf in this folder serves as complete documentation for MuRAT4.0. This README file and the *Murat_input_.m* files in this folder act as additional documentation.

We recorded a Video Tutorial! Just go to the [Volcano Earth Imaging group page](https://www.lucadesiena.com), scroll down click on the video under the Murat Suite link.

*Installation*
------------

**Requirements.** MuRAT runs on Mac, Linux and Windows with MATLAB R2021b or higher (the tests run on R2021b with GitHub Actions). It needs the Signal Processing, Curve Fitting, Mapping, Optimization and Global Optimization Toolboxes. The Parallel Computing Toolbox is optional and makes the data and inversion steps faster.

**Get the code.** Clone the repository, or download the ZIP of the [latest release](https://github.com/LucaDeSiena/MuRAT/releases/latest) and unzip it:

```bash
git clone https://github.com/LucaDeSiena/MuRAT.git
cd MuRAT
```

You can also open the repository directly in MATLAB Online with the *Open in MATLAB Online* badge above; this needs a MATLAB licence that includes the toolboxes listed above.

**Set the path.** Nothing needs to be compiled or installed. Run MuRAT from the repository folder: *MuRAT.m* adds the *bin* and *Utilities_Matlab* folders to the MATLAB path at every run.

**Included code and data.** Two packages not included in standard MATLAB installations are provided in *Utilities_Matlab*:

1. A SAC file reader (`fget_sac.m`) written from scratch by the MuRAT authors (MIT licence), producing an identical header struct to the routines originally published by Zhigang Peng at [his SAC tutorial page](http://geophysics.eas.gatech.edu/classes/SAC/). The tests read waveforms from the sample datasets included in this repository.
2. The [Regularization Toolbox](https://www.mathworks.com/matlabcentral/fileexchange/52-regtools?s_tid=prof_contriblnk) was created by Per Christian Hansen and available from Matlab File Exchange.

Three sample datasets (Mount St. Helens, Romania, and Toba) are included and allow the user to obtain sample models. The datasets work with the three corresponding *Murat_input_.m* files that show examples of what the user can get with the code.

**Check the installation.** In MATLAB, from the repository folder:

```matlab
results = runtests('Tests');
assertSuccess(results);
```

Then run the Toba example, which takes two to three minutes on a laptop and writes its results to the *Toba* folder:

```matlab
inputFile = fullfile(pwd, 'Murat_inputToba.m'); MuRAT
```

*Instructions in a nutshell*
------------

The current version works following these steps:

1. Install MuRAT (see *Installation*) and work in the repository folder.

2. Open one of the three input .m files, providing a step-by-step explanation of all inputs (*Murat_inputMSH.m*, *Murat_inputRomania.m*, or *Murat_inputToba.m*) and create your own.

3. Use a velocity model, storing it in the corresponding folder. A 3D model has columns [Latitude, Longitude, Altitude (meters), velocity], as in *modvMSH.txt*; a 1D model has columns [depth (km), radius (km), Vp, Vs], as in *iasp91.txt*. If you haven't one, you can use either iasp91 or LITHO1.0, included in the package.

4. MuRAT works with [SAC files](https://ds.iris.edu/files/sac-manual/) that must be stored in a single folder and corrected for the instrument function. The files must have populated headers. Your SAC headers get tested anyway; the result is shown in an Excel file. The code takes from the header the following fields:
***a)*** The P-wave picking in the reference time of the waveform (in seconds);
***b)*** The coordinates of the event in degrees - beware, *the earthquake depth must be in kilometers*;
***c)*** The coordinates of the station - beware, *the station elevation must be in meters*;
***d)*** The origin time of the event (optional) in seconds.

5. Run MuRAT and select the name of *Murat_input_* file desired.

   For headless/batch operation, pre-define the input file path and run MuRAT without the interactive file dialog:
   ```matlab
   inputFile = '/path/to/Murat_inputToba.m'; MuRAT
   ```
   or from the system command line:
   ```bash
   matlab -r "inputFile = '/path/to/Murat_inputToba.m'; MuRAT; exit"
   ```

*Workflow*
--------

A. ***Start from the Murat_input..m files***

The input files are self-explanatory and provide detailed descriptions of every input and references to papers you can use to set them. If you have a 3D velocity model, use *Murat_inputMSH.m* otherwise start from either *Murat_inputRomania.m* or *Murat_inputToba.m*, the examples for 3-component data.

B. ***Read the Documentation***

The Documentation includes a summary of the theory underlying attenuation imaging: read it to understand the approximations used to process data, forward model kernels, and invert observations.

C. ***Understand the output text files***

All the output files (.mat, .txt and .xlsx) and figures are stored in the **TXT** sub-directories in the **Label** folder, created in the working directory. A list of the output files and what they contain is provided in the following. Ascii files contain the models in degrees (longitude, latitude) and metres (altitude). We strongly suggest imaging the TXT files using the [GeophysicalModelGenerator](https://github.com/JuliaGeodynamics/GeophysicalModelGenerator.jl).

D. ***Set damping, smoothing and damping sweeps***

The Qc and Q inversions are regularised with one damping and one smoothing value per frequency (*Murat.input.dampingValueQc*, *dampingValueQ*, *smoothingValueQc*, *smoothingValueQ*). Since MuRAT 4.1, **damping is relative to the inversion matrix**: the penalty is (damping × ‖A‖)² × ‖m‖², where ‖A‖ is the largest singular value of the (weighted) matrix. A value of 1 weighs model norm and data misfit equally, and the same value acts alike for Qc and Q and across datasets. Values between 0.01 and 1 are a sensible range; left empty, damping is 0.1. Damping values from earlier input files are not interchangeable.

With *Murat.input.inversionMethod = 'Tikhonov'*, the smoothing value is the weight of a first-difference (gradient) regulariser on the model grid, also relative to ‖A‖; leave it empty or 0 for damping only. For *'Particle'*, *'Annealing'* and *'Global'*, it is the correlation length of the model covariance.

To compare damping values, set *Murat.input.dampingSweepValues* (e.g. `[0.03 0.1 0.3]`). Data processing and forward modelling run once; each value is then applied to Qc and Q at all frequencies and inverted separately, with results saved in its own folder (*Label_damp_0p1*, ...) together with a *Murat_damp_0p1.mat* file. Existing folders with the same names are archived as *_old*, *_old_2*, etc. Leave it empty (`[]`) for a normal single run.

Small damping values (below about 0.1) may need more than *Murat.input.MaximumIterations* to converge; MuRAT then prints a warning, and you should increase the iterations or the damping.

E. **Understand the output figure files**

Beware, *.fig* figures are created with the invisible option in Matlab. There are two ways to open them:

(1) Use the function *openfig(..,'visible')* to open them from the command window.

(2) Click twice on the figure file and type *shg* in the command window.

All the figures are stored in subdirectories in the **Label** folder, created in the working directory:

*Structure of the Label Folder*
--------

------------

* **TXT directory**

------------

In all file names, *F* is the central frequency, with *_* for the decimal point (e.g. *1_5* for 1.5 Hz). Map figures are saved as a 3D *.fig* and three *.png* sections (*_H*, *_SN*, *_WE*).

*peakdelay_F_Hz.txt*, *Qc_F_Hz.txt* and *Q_F_Hz.txt*:  The 3D models of the parameters at different frequencies. The first three columns of all text files correspond to Longitude, Latitude, and altitude in metres (negative below sea level; the header calls it *Depth*). The fourth column is the mapped parameter: the logarithm of the peak delay relative to its travel-time trend, inverse Qc, or inverse Q. They contain a minimum of five columns (for *Peak Delay*) that can be imported to show the locations of the anomalies in a simple (x,y,z) reference system. The fifth column shows blocks hit by at least one ray. Qc and Q are solved with an inversion and thus have (1) the sixth and seventh columns that correspond to the input and output of the checkerboard test; (2) the eighth and ninth columns that correspond to the input and output of the spike test.

*Murat.mat*: A Matlab structure containing all inputs and data the code produces.

*DataHeaders.xlsx*: A file containing all header variables of the SAC files used for the mapping, useful for data selection.

------------

* ***Checkerboard directory***

------------

      Qc subdirectory

*Qc-Checkerboard_F_Hz.fig* and *Qc-Checkerboard_F_Hz_H/SN/WE.png*: These figures show the input and output of the Qc checkerboard test in the 3D space (*.fig*) and through cross-sections (*.png*).

      Q subdirectory

*Q-Checkerboard_F_Hz.fig* and *Q-Checkerboard_F_Hz_H/SN/WE.png*: These figures show the input and output of the Q checkerboard test in the 3D space (*.fig*) and through cross-sections (*.png*).

      PD subdirectory

*PD-HitMap_F_Hz_H/SN/WE.png*: Ray hit maps for the peak-delay regionalisation, which has no checkerboard test.

------------

* ***Rays and Kernels directory***

------------

*Rays_PeakDelay_F_Hz.png* and *Rays_Q_F_Hz.png*: These figures show how rays develop in 3D for the Peak Delay and Q measurements. It plots them on three slices (WE, SN, Z). The fourth panel shows the location of the area on the Earth.

*Kernel_F_Hz* figures: Each *.fig* figure has two panels showing the sensitivity kernels in the entire 3D space (left) and the normalised kernels in the chosen inversion grid (right). This reduction implies several hypotheses: the most important is that most energy is still in the grid (the difference is generally < 1% if all sources and stations are in the inversion grid). The *.png* figures are sections in the WE, SN, and Z directions. Figures are produced for all frequencies.

------------

* ***Results directory***

------------

      PeakDelay subdirectory

*Peak-Delay-3D_F_Hz_.fig* and *Peak-Delay-3D_F_Hz__H/SN/WE.png*: Peak delay maps in 3D (*.fig*) and across sections (*.png*).

      Q subdirectory

*Q-3D_F_Hz.fig* and *Q-3D_F_Hz_H/SN/WE.png*: Total attenuation maps in 3D (*.fig*) and across sections (*.png*).

      Qc subdirectory

*Qc-3D_F_Hz.fig* and *Qc-3D_F_Hz_H/SN/WE.png*: Coda attenuation maps in 3D (*.fig*) and across sections (*.png*).

*Qc_vs_frequency.png*: Relationship between average coda attenuation and frequency across the dataset.



  ------------

* ***Spike directory***

------------
      Qc subdirectory

*Qc-Spike_F_Hz.fig* and *Qc-Spike_F_Hz_H/SN/WE.png*: These figures show the input and output of the Qc spike test in the 3D space (*.fig*) and through cross sections (*.png*).

      Q subdirectory

*Q-Spike_F_Hz.fig* and *Q-Spike_F_Hz_H/SN/WE.png*: These figures show the input and output of the Q spike test in the 3D space (*.fig*) and through cross sections (*.png*).

------------

* ***Tests directory***

------------

*Clustering/ClusteringQc_F_Hz.png* and *ClusteringQ_F_Hz.png*: These figures show all rays used on the map (black, discarded) against those after declustering (red).

*Qc/Qc_analysis_F_Hz.png* and *.fig*: Analysis figure showing coda attenuation quality and residuals per frequency.

*PeakDelay/PD_analysis_F_Hz.png* and *.fig*: Peak-delay vs travel-time figure for assessing data quality.

*Q/CN_analysis_F_Hz.png* and *.fig*: Coda-normalisation figure comparing data to the analytical forward model.

*LCurve/L-curve_Qc_F_Hz* and *L-curve_Q_F_Hz* (.fig and .png): L-curves for the Qc and Q inversions, to help choose the damping parameters (see *Set damping, smoothing and damping sweeps* above). They only appear when using a Tikhonov inversion, and show the effect of damping only, not of smoothing. Separate files (*_Checkerboard_*, *_Spike_*) are written for the synthetic tests.

*VTest.fig*: With a 3D velocity model, the model is also available as a figure in Matlab format. It can be loaded in Matlab and show the vertical and horizontal slices defined in *Figures Sections*.

------------

*Citing MuRAT*
------------

To cite MuRAT, please use the Zenodo DOI:

> Luca De Siena et al. (2026). *MuRAT: a multi-resolution seismic attenuation tomography code* (v4.1.2). Zenodo. <https://doi.org/10.5281/zenodo.13996751>

A machine-readable citation is available in [CITATION.cff](CITATION.cff). On GitHub, the **Cite this repository** button (top-right of the repository page, under *About*) generates formatted citations automatically from that file.

If you use MuRAT for your research and publications, please also cite the following method papers, depending on the techniques you use:

**Q (Total attenuation)**:

1. De Siena, L., C. Thomas, and R. Aster. "Multi-scale reasonable attenuation tomography analysis (MuRAT): An imaging algorithm designed for volcanic regions." Journal of Volcanology and Geothermal Research 277 (2014): 22-35. - *Older release that discusses the code for coda-normalisation, also used in the early works of Prudencio et al. 2015, a,b, GJI*

2. De Siena, L., G. Chiodini, G. Vilardo, E. Del Pezzo, M. Castellano, S. Colombelli, N. Tisato, and G. Ventura, 2017. Source and dynamics of a volcanic caldera unrest: Campi Flegrei, 1983–84. Scientific reports: Nature Journals 7, 8099. - *Recent implementation of the Coda Normalization method with correction for coda attenuation variations*

3. Feng, Y., Ai, Y., De Siena, L., He, Y., Jiang, M., Mon, C. T., et al. (2026). Seismic attenuation tomography in Central Myanmar and its implications on continental subduction and arc magmatism. Journal of Geophysical Research: Solid Earth, 131, e2025JB032147. - *Most recent application of Q imaging to lithospheric scale*

**Qc and Peak Delay (Absorption and scattering)**:

1. De Siena L., Calvet, M., Watson, K.J., Jonkers, A.R.T. and Thomas, C., 2016. Seismic scattering and absorption mapping of debris flows, feeding paths, and tectonic units at Mount St. Helens volcano. Earth and Planetary Science Letters, 442, pp.21-31. - *Implementation of the older peak delay and Qc technique, both with regionalisation*

2. De Siena L., A. Amoruso, E. Del Pezzo, Z. Wakeford, M. Castellano, L. Crescentini, 2017.
Space-weighted seismic attenuation mapping of the aseismic source of Campi Flegrei 1983–84
unrest. Geophysical Research Letters, 44.4 pp. 1740-1748. - *First implementation with kernels for Qc*

3. Del Pezzo, E., De La Torre, A., Bianco, F., Ibanez, J., Gabrielli, S., and De Siena, L. (2018). Numerically Calculated 3D Space-Weighting Functions to Image Crustal Volcanic Structures Using Diffuse Coda Waves. - *Numerical implementation of kernel functions*

4. Sketsiou P., F. Napolitano, A. Zenonos, L. De Siena, (2020). New insights into seismic absorption imaging. Physics of the Earth and Planetary Interiors, 298, 106337. - *Comprehensive review of the method and future outlooks*

5. Napolitano, F., De Siena, L., Amoroso, O., Ágústsdóttir, T., Benediktsdóttir, Á., Palo, M., et al. (2025). Scattering and absorption imaging of the Hengill high-temperature geothermal area, southwest Iceland. Journal of Geophysical Research: Solid Earth, 130, e2024JB030731. - *Most recent application*

*Contributing and support*
------------

Contributions are welcome: bug reports, fixes, documentation, examples and new features. Please read [CONTRIBUTING.md](CONTRIBUTING.md) for the full guidelines. In short:

* **Report a bug or request a feature:** open an issue at <https://github.com/LucaDeSiena/MuRAT/issues>, including your MATLAB release, operating system, the input file you used and the complete error message.
* **Ask a question:** check this README, *Documentation_MuRAT.pdf* and the [Wiki](https://github.com/LucaDeSiena/MuRAT/wiki) first, then open an issue with the label *question*.
* **Contribute code or documentation:** fork the repository, create a branch from `master`, add or update tests in the *Tests* folder, and open a pull request.
* **Run the tests locally** from the repository root:

```matlab
  results = runtests('Tests');
  assertSuccess(results);
```

  The same tests run automatically on GitHub Actions (see the *test* badge above).

The people who have contributed substantially to MuRAT are listed in [AUTHORS.md](AUTHORS.md).



*Disclaimer*
------------

Although we have cross-checked the whole code, we cannot warranty it is exempt from bugs. The package is provided as-is; we will neither be held responsible for any use you make of it nor for the results and conclusions you may derive using MuRAT.

*Funding*
------------

Some developments of this software package were funded by the Deutsche Forschungsgemeinschaft under grant number 449466527.
