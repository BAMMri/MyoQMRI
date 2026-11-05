[![PyPI](https://img.shields.io/pypi/v/myoqmri?color=brightgreen)](https://pypi.org/project/myoqmri/)
[![Python](https://img.shields.io/pypi/pyversions/myoqmri)](https://pypi.org/project/myoqmri/)
[![License](https://img.shields.io/pypi/l/myoqmri)](https://pypi.org/project/myoqmri/)

# MyoQMRI

This project is an open-source effort to put together tools for quantitative MRI 
of the muscles. 
Current features include:

* multi echo spin echo sequence, written in PyPulseq (v1.4.2)
* fast water T2 mapping from multi echo spin echo images
* fat water separation from 2 echo gradient echo data

Disclaimer: As of now, everything here was only tested on Siemens data.

## Setup

### Virtual environment

We recommend creating a virtual environment.  
Do this with

```
python -m venv /path/to/new/virtual/environment
```

If you are on Windows, this will look something like this:

```
python -m venv C:\path\to\new\virtual\environment
```

Depending on your distribution, you may need to use python3 instead of python as command. If there are any problems concerning the creation of the virtual environment or
its use, refer to: https://docs.python.org/3/library/venv.html

To activate the virtual environment, run:

```
source /path/to/new/virtual/environment/bin/activate
```

On Windows:

```
C:\path\to\new\virtual\environment\Scripts\activate.bat
```

To deactivate the virtual environment, run:

```
deactivate
```

### Installation

#### Download and install via GitHub (recommended)

It is recommended to install MyoQMRI directly from GitHub. This will ensure you get the latest updates.
The git repository contains the compiled pulseq multi echo spin echo sequence, all analysis tools and example data.  
Download it via

```
git clone https://github.com/bammri/MyoQMRI
```

or manually via the webpage.  
Install it with

```
pip install -e /path/to/folder/MyoQMRI
```

If you want to use cuda for GPU support, install the optional dependencies via

```
pip install -e /path/to/folder/MyoQMRI[cuda]
```

On Windows:

```
pip install -e C:\path\to\folder\MyoQMRI
```


#### Install via PyPI

MyoQMRI is also on PyPI, you can easily install it via 

```
pip install myoqmri
```
if you have cuda, also install the optional dependencies

```
pip install myoqmri[cuda]
```

Note that the version on PyPI might not be up to date.


## Multi-Echo Spin Echo Sequence

The `mese_leg.seq` sequence file can be directly used for data acquisition. For instructions on how to install the pulseq interpreter and bring the sequence 
to the scanner, see [https://github.com/pulseq/tutorials](https://github.com/pulseq/tutorials).

### Adapting the sequence to your needs (optional)

The sequence was developed for imaging of the thighs. In principle, however, it is possible to easily adapt it for other body regions.  
For this,

* Copy the `write_pulseq_mese_leg.py` file
* Rename the file and the `seq_filename` variable within
* Edit the `fov_x` and `fov_y` variables (and the `Nx, Ny` accordingly to keep 
the resolution the same)
* Execute the code in the terminal with: `python write_pulseq_your_seqname.py`

The `.seq` and `.json` file are written into the current working directory.

There is also a Jupyter Notebook version of the `write_pulseq_mese_leg.py` in `PyPulseqSequence` with which you can play.

### Reconstruction

Data from the `mese_leg.seq` is reconstructed offline.

* Transfer the raw data from the scanner
* Copy `mese_leg.json` and `mese_leg.seq` into the same folder as the `.dat` file
* Run `raw2nii_pulseq_mese_leg /path/to/input/folder /path/to/output/folder`

The code outputs a `.nii.gz` and an according `.json` file into an `/mr-anat` folder.

<a name="prepare-dicom-data">

## Prepare DICOM data
</a>

Dicom files need to be converted to the ormir-mids format.  
For this, we use the ormir-mids converter (for more information see [https://github.com/ormir-mids/ormir-mids](https://github.com/ormir-mids/ormir-mids)).

The conversion is done with:

```
dcm2omids -r -a PATIENT_ID /path/to/input/folder /path/to/output/folder 
```

Note: Output folder must exist.

#### Additional step for fragmented data

If one logical acquisition (which needs joining into one 4D volume) is spread across multiple series, we need to provide a `series_config.json` file to tell the converter which acquisitions belong to a group.
This is the case for Dixon MEGRE, since the data is split into magnitude and phase data for each echo.
Copy the `series_config.json` file from the example data and edit it to contain the according folder names (as in the example `series_config.json`) of your data or the series number of the acquisition (as in the `series_config_alternative.json` file).
Note that the number in front of the folder name does not necessarily correspond to the series number (as is the case for the example data), depending on how the data was reconstructed and exported from the scanner.  
Then, the conversion to ormir-mids can be executed as described above, the converter automatically looks for the `series_config.json` file in the input folder.

## T2 Mapping From Multi-Echo Spin Echo

The main function is used to obtain **water T2** and **fat fraction** from multi-echo spin echo images as described in  [Marty et al. ](https://doi.org/10.1002/nbm.3459)

This implementation uses the GPU for the generation of a dictionary of signals through [Extended Phase Graph simulation](https://doi.org/10.1002/jmri.24619).

Ideally, you should work with the ormir-mids format. See Section [Prepare DICOM data](prepare-dicom-data) above for instructions. However, as of now, it is also possible to use the code with dicom images.

In case of dicom data, the dataset must be a directory containing 2D DICOM images from a multiecho spin echo acquisition, ordered as (slice1echo1 - slice2echo1 - ... - slice1echo2 - slice2echo2 - ...).

### Usage

   usage: waterT2 [-h] [--fit-type T] [--bids] [--path-is-nifti] [--fat-t2 T2] 
                  [--noise-level N] [--nthreads T] [--plot-level L] 
                  [--t2-limits min max] [--b1-limits min max] [--use-gpu] 
                  [--ff-map dir] [--register-ff] [--etl-limit N] 
                  [--out-suffix ext] [--slice-range start end] 
                  [--refocusing-width factor] [--exc-profile path] 
                  [--ref-profile path] path
    
    Fit a multiecho dataset
    
    positional arguments:
      path                  path to the dataset
    
    optional arguments:
      --bids                use muscle-BIDS format for input/output
      --path-is-nifti       set if path is pointing directly to a nifti file
      -h, --help            show this help message and exit
      --fit-type T, -y T    type of fitting: T=0: EPG, T=1: Single exponential, 
                            T=2: Double exponential (default: 0)
      --fat-t2 T2, -f T2    fat T2 (default: 151)
      --noise-level N, -n N
                            noise level for thresholding (default: 300)
      --nthreads T, -t T    number of threads to be used for fitting (default: 12)
      --plot-level L, -p L  do a live plot of the fitting (L=0: no plot, L=1: show 
                            the images, L=2: show images and signals)
      --t2-limits min max   set the limits for t2 calculation (default: 20-80)
      --b1-limits min max   set the limits for b1 calculation (default: 0.5-1.2)
      --use-gpu, -g         use GPU for fitting
      --ff-map dir, -m dir  load a fat fraction map
      --register-ff, -r     register the fat fraction dataset
      --etl-limit N, -e N   reduce the echo train length
      --out-suffix ext, -s ext
                            add a suffix to the output map directories
      --slice-range start end, -l start end
                            Restrict the fitting to a subset of slices
      --refocusing-width factor, -w factor
                            Slice width of the refocusing pulse with respect to the 
                            excitation (default 1.2) (Siemens standard)
      --exc-profile path    Path to the excitation slice profile file
      --ref-profile path    Path to the refocusing slice profile file

Note for Windows users: Currently, the (default) multithreading does not work on Windows. Simply run the code with the option `-t 1` and it should work fine.

The script produces a T2 and a B1 map. It also yields a fat fraction estimation from the EPG fitting. This approximates the result of a three-point Dixon acquisition relatively precise. However, this result can be unreliable when accurate fat fraction maps are needed. Therefore, it is advised to use an additional acquisition which is dedicated to fat fraction quantification.

#### Example

```
waterT2 --bids --path-is-nifti -n100 PATNAME_mese.nii.gz
```

### Slice profile

An accurate slice profile is crucial to obtain accurate results. By default, a hanning-windowed sinc pulse is used, and the refocusing pulse has a 1.2x the slice width of the excitation pulses. This reflects the parameters of the standard Siemens Spin Echo sequence.

External slice profile files can be provided. They are text files with angle values (in degrees) across half the profile (i.e. starting with ~90 or ~180 and decreasing), with one value per line.

Either none or both slice profiles must be given, and both slice arrays must contain the same number of samples.

Example:

    90
    89.8014
    89.2106
    88.2423
    86.9198
    85.2734
    83.3385
    81.1537
    78.7585
    76.1921
    ...


## Fat Water Separation
The 2-echo fat water separation uses an algorithm by the BMRR group in Munich, which utilizes hirarchical multi-resolution graph-cuts (for more information see 
[https://github.com/BMRRgroup/2echo-WaterFat-hmrGC](https://github.com/BMRRgroup/2echo-WaterFat-hmrGC)).  

### Download and Install Package

Download the code via

```
git clone https://github.com/BMRRgroup/2echo-WaterFat-hmrGC
```

or manually via the webpage.  
Install it with

```
pip install -e /path/to/folder/2echo-WaterFat-hmrGC
```

### Usage

    usage: fatwater path_in path_out [-h] [-e ECHONUMS ECHONUMS] [-c FATSHIFT [FATSHIFT ...]] [-a RELAMPS [RELAMPS ...]] [-ph]

    Compute fat/water images and a fat fraction map from dual echo data

    options:
      -h, --help            show this help message and exit
      -e ECHONUMS ECHONUMS, --echonums ECHONUMS ECHONUMS
                            if data contains more than two echoes, provide which
                            echoes to use, default: first two echoes
      -c FATSHIFT [FATSHIFT ...], --fatshift FATSHIFT [FATSHIFT ...]
                            Chemical shift of fat peak(s) in ppm, default: 3.5
      -a RELAMPS [RELAMPS ...], --relamps RELAMPS [RELAMPS ...]
                            Relative amplitude of fat peaks, default: 1
      -ph                   if given, the code additionally outputs the phase of
                            the computed fat and water images

The script internally calls the fat/water separation computation from the `2echo-WaterFat-hmrGC` package. It computes fat and water images and also computes the fat fraction map from these images.

#### Example

```
fatwater path/to/input/folder path/to/output/folder
```

## Usage Example for complete analysis workflow

Here, we demonstrate the workflow of the proposed pipeline. This can be reproduced and tested by using the data in the `example_data` folder. However, note that there is no raw data contained in the `example_data` due to its large file size. Instead, we included the already reconstructed MESE data in the folder `sub-01` so you can follow the rest of the pipeline. Note that there is also some MESE data from a vendor sequence. For this usage example you can ignore it.  
It is assumed that you already installed everything as described above.
The example uses Linux file structure. If you are on Windows, you need to adjust the file paths accordingly (e.g. `C:\Users\user\UsageExample`).

In our example, all data is stored in the folder `/home/user/UsageExample`. It contains:
* raw data file from the PyPulseq MESE sequence: `PATIENT.dat`
* the `mese_leg.seq` and `mese_leg.json` files
* a folder `PATIENT_megre` containing the MEGRE data (in this case 2-point-Dixon from a Siemens sequence) and the apropriate `series_config.json` file

First, we use the reconstruction script to reconstruct the MESE data and save it in the ORMIR-MIDS format.
For this, the raw data needs to be stored in a folder together with the `mese_leg.seq` and `mese_leg.json` files. The reconstruction script reads the sequence trajectory from the `.seq` file and sequence parameters from the `.json` file.
We can run:

```
raw2nii_pulseq_mese_leg 01 /home/user/UsageExample /home/user/UsageExample
```
The first argument is the identification number of the patient, the second argument provides the path to the folder containing the data, the third argument is the folder to which you want to store the result. Note that the output folder must exist.
This will create a `sub-01/mr-anat` folder (if it does not exist yet) within the target folder containing a `sub-01_MESE.nii.gz` and a `sub-01_MESE.json` file.  
Furthermore, we need to convert the dicom Dixon data into ORMIR-MIDS as well.
In addition to the folders containing the magnitude and phase images of the two echoes, we need a `series_config.json` file, which lists the according folder names or the series number of the acquisition (both options are shown in the two provided `series_config.json`  files).
The conversion is done by running

```
dcm2omids -r -a 01 /home/user/UsageExample/PATIENT_megre /home/user/UsageExample/
```
The `-r` allows a recurse into subfolders, the `-a` enables the use of an anonymized name, in this case `01` as also used above for the MESE data. The other arguments are the same as above. This will (again) create a `sub-01/mr-anat` folder (if it does not exist yet) containing the nifti files for the magnitude (`sub-01_MEGRE.nii.gz`)and phase (`sub-01_part-phase_MEGRE.nii.gz`) images, as well as json files containing meta information.  

For the T2 computation we run
```
waterT2 --bids --path-is-nifti mr-anat/sub-01_MESE.nii.gz
```
on the MESE data, which produces T2, B1 and fat fraction maps. These will be saved into an `mr-anat/mr-quant` folder, which will be generated if it does not exist. Note that this folder is generated (or must exist) in the directory from which the script is executed. This means, you need to execute the script from the `sub-01` folder. Also note that you can ignore the warning `Warning: signals could not be saved`.

For the fat fraction, we need to compute fat and water images from the Dixon data. For the basic computation run
```
fatwater /home/user/UsageExample/sub-01/mr-anat /home/user/UsageExample/sub-01/mr-anat
```
This outputs a fat image, a water image and a fat fraction map. Everything will, again, be saved into an `mr-anat/mr-quant` folder.


## Git repositories of the constituents

### Pulseq/PyPulseq

https://pulseq.github.io/index.html  

### Ormir-mids

https://github.com/ormir-mids

### MyoQMRI

https://github.com/bammri/MyoQMRI

### Fat water separation

https://github.com/BMRRgroup/2echo-WaterFat-hmrGC


## Citing

### PyPulseq

Ravi KS, Geethanath S, Vaughan JT. PyPulseq: A python package for MRI pulse 
sequence design. Journal of Open Source Software, 2019;4:1725.  

### Pulseq mese sequence

Schäper J, Santini F, Weidensteiner C. *A standardized open-source MESE sequence 
implemented in PyPulseq for reproducible water T2 quantification in skeletal 
muscle*, Proceedings of the International Society for Magnetic Resonance in 
Medicine (ISMRM) 2025  

### Water T2 quantification

Santini F, Deligianni X, Paoletti M, et al., *Fast open-source toolkit for water 
T2 mapping in the presence of fat from multi-echo spin-echo acquisitions for 
muscle MRI*, Frontiers in Neurology 2021, https://doi.org/10.3389/fneur.2021.630387.  

### Fat water separation

Stelter J et al. *Hierarchical multi-resolution graph-cuts for water-fat-silicone 
separation in breast MRI*, IEEE Transactions on Medical Imaging, 2022, 
DOI: 10.1109/TMI.2022.3180302, https://ieeexplore.ieee.org/document/9788478  

Eggers H, Brendel B, Duijndam A, Herigault G. *Dual-echo Dixon imaging with 
flexible choice of echo times*, Magnetic Resonance in Medicine, 2010, 
DOI: 10.1002/mrm.22578, https://doi.org/10.1002/mrm.22578  

# Authors and Acknowledgment

### Main contributors

* Jessica Schäper
* Francesco Santini
* Claudia Weidensteiner

EPG code was made possible by Matthias Weigel.

This project was supported by

* [FSRMM](https://www.fsrmm.ch/)
* [SNF](http://www.snf.ch/) (grant number 320030_172876)







