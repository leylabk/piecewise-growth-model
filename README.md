# Growth Model Analysis and Cut-Off Point Estimation in R

## Overview

This repository provides an R-based analysis of cumulative mortality data using classical growth models and cut-off point estimation techniques.

The study focuses on fitting **Exponential, Gompertz, and Logistic growth models** to both the entire dataset and its segmented portions. 
The segmentation is performed based on estimated **cut-off points** in mortality trends using a generalized growth model.

Since a single growth model may not adequately capture the complex dynamics of real-world epidemic data, 
this study proposes a **piecewise growth modeling approach**. By fitting separate growth models to different segments of the data, 
the proposed approach aims to improve model accuracy, flexibility, and interpretability across distinct phases of the epidemic.

## Purpose

The main objectives of this analysis are to:

- Model cumulative mortality over time using classical growth models.
- Compare model performances using the Akaike Information Criterion (AIC) and Bayesian Information Criterion (BIC).
- Identify key cut-off points in the progression of cumulative mortality.
- Fit separate growth models to each identified segment.
- Evaluate the performance of piecewise growth models.
- **Propose a flexible modeling framework for situations in which a single growth model fails to adequately capture the underlying mortality dynamics.**

## Repository Contents

| File | Description |
|---|---|
| `codes.R` | Main R script for fitting growth models to the full dataset and its segmented portions. |
| `dataset.xlsx` | Input dataset in Excel format. |

## Methodology

The analysis consists of the following main steps:

1. **Data Preparation:** Importing and preparing the cumulative mortality dataset.
2. **Full-Data Model Fitting:** Fitting Exponential, Gompertz, and Logistic growth models to the entire dataset.
3. **Model Comparison:** Evaluating and comparing model performances using AIC and BIC.
4. **Cut-off Point Estimation:** Identifying potential cut-off points in mortality trends using a generalized growth model.
5. **Segmented Model Fitting:** Dividing the dataset into segments based on the estimated cut-off points and fitting separate growth models to each segment.
6. **Piecewise Growth Modeling:** Evaluating the proposed piecewise approach to capture changes in mortality dynamics more effectively.

## Requirements

The analysis was conducted in R. The following packages are required:

- `minpack.lm`
- `readxl`

### Installation

Install the required packages using the following commands:

```r
install.packages(c("minpack.lm", "readxl"))
```

## Data Availability

The dataset analyzed in this study was obtained from the publicly available [**TURCOVID19**](https://turcovid19.com) repository.

The original dataset is distributed under the **Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International (CC BY-NC-ND 4.0)** license.

We gratefully acknowledge the availability of this open data source, which made the analysis presented in this study possible.

Please refer to the original data source for further information regarding data access and licensing conditions.

## Citation

This repository contains code developed as part of a doctoral research project focusing on growth modeling and cut-off point analysis.

The code was used to obtain the results reported in the following published research article. 
**If you use this code in your research, please cite the original article:**

Karabenli, L. B., & Altunay, S. A. (2026). The cut-off point estimation for piecewise function-based growth model. Journal of Applied Statistics, 53(14), 2784–2800. https://doi.org/10.1080/02664763.2025.2611294

### Free Access to the Published Article

Readers without institutional or subscription-based access can read the published article using the following free ePrint link (limited to 50 accesses):

**[Read the Full Article – Free Access](https://www.tandfonline.com/eprint/YQPXSDRKMEGGMZNW4Y5J/full?target=10.1080/02664763.2025.2611294)**

**Keywords:** Growth Models, Exponential Model, Gompertz Model, Logistic Model, Cumulative Mortality, 
Cut-Off Point Estimation, Piecewise Growth Modeling, R Programming.
