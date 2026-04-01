# The Cross-Context Threshold Test: Detecting Discrimination Under Environmental Shifts

This repository contains code and data to reproduce the experiments in our AISTATS 2026 paper.

- /data include the subfolders /source, /input, /output, and /cache.
  - /source includes the raw data files that are either csv files from US Census or prepared data from published papers' github repos, or other third party data sources.
  - /input includes the cleaned data ready for experiments. They are created from one or multiple files in /data/source folder.
  - /output contains the fitted model file(The fitted model files (~500MB) are not included in the repository due to size limits and are generated locally during execution.), the output data file (.csv).
  - /cache includes the data files produced by data preprocess steps that are time-consuming (some steps take hours to finish in a 2019 Macbook Pro).
- /model includes the model codes (.Stan). It includes two subfolders /original and /vod. The models in /original are borrowed from existing work (refer to the Stanford repo). The /vod contains the new models that designed for the veil-of-darkenss test.
- /experiment includes the code snippets, each calls a model to fit a data (data in folder /data/input), and save the result in folder /data/output.
- /preprocess includes the code snippets that transform the files in /data/source to files in /data/input, ready for experiments.

To reproduce all the results for the paper, one can follow the steps below:

### step 1:

Download the file from https://5harad.com/data/sqf.RData and put it in the source folder as:

data/source/sqf.RData

Download the file from https://eogdata.mines.edu/nighttime_light/annual/v21/2012/ and put it in the source folder as:

data/source/VNL_v21_npp_201204-201212_global_vcmcfg_c202205302300.average_masked.dat.tif

Delete the content in the following folders (do not delete the folders, just leave it empty).

- /data/input
- /data/cache
- /data/output

### step 2:

Recreate the content in /data/input by running the code snippets in /preprocess.
We do preprocess separate from experiments, since it can take hours. It is computationally expensive to determine if a police stop record falls in the inter-twillight period in the span of a year.

- nyc_stop.Rdata - the orginal dataset
- nyc_stop_vod.RData

### step 3:

Recreate the content in /data/output by running the code snippets in /experiment.
The fitted model file will be created locally as you run the code (which were too large to upload in the github repo).
Note that the timestamp is created in real-time and different for each run. We can detect variantions for the same experiment in multiple runs.

Currently, /experiment includes the following R files to run a single experiment.

- stopBiasOriginal.R: use the original model and data from Stanford paper
- stopBiasVOD2dists.R: use the original model from Stanford and apply to daylight and darkness datasets separately.
- stopBiasVOD1distThresDrop.R: use the new models and the veil-of-darkness data.
- simulation.R: run the simulation experiment.

The run time for experiments can vary from a few minutes to half an hour.

### step 4:

Recreate the data for dashboard visualization by running the cells in the python script/notebook:

1. createVisData.ipynb
2. createVisData_lightPollution.py

## References:

The code are heavily borrowed from two projects:

- Stanford: https://github.com/5harad/fasttt
- Michgan State: https://cj.msu.edu/community/mjsc/vod-analysis-walkthrough.html

The source data is from:

- Stanford: https://github.com/5harad/fasttt

If you find this work useful, please cite:

```bibtex
@inproceedings{yuan2026cctt,
  title={The Cross-Context Threshold Test: Detecting Discrimination Under Environmental Shifts},
  author={Yuan, Jun and Ye, Xinyue},
  booktitle={Proceedings of the 29th International Conference on Artificial Intelligence and Statistics (AISTATS)},
  year={2026}
}
```
