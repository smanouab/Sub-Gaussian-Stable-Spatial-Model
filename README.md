# Sub-Gaussian-Stable-Spatial-Model
R implementations and computational tools for Sub-Gaussian Stable Spatial Models, including general nesting structures, Monte Carlo EM estimation, Bayesian disease mapping and Elastic-Net regularization.

---
title: "🌍 Sub-Gaussian Stable Spatial Modelling"
subtitle: "General Nesting Structures, EM Estimation and Regularization"
author: "Solym M. Manou-Abi, Nicodème Atchade, Marie Claire Ayecoro and Penouel Kpatinvo"
date: "`r Sys.Date()`"
output:
  html_document:
    toc: true
    toc_depth: 3
    toc_float:
      collapsed: false
      smooth_scroll: true
    number_sections: false
    theme: flatly
    highlight: tango
    code_folding: show
    df_print: paged
    self_contained: true
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(
  echo = TRUE,
  warning = FALSE,
  message = FALSE,
  fig.align = "center",
  out.width = "90%"
)
```

<div align="center">

# 🌍 Sub-Gaussian Stable Spatial Modelling

### General Nesting Structures, EM Estimation and Regularization

**A unified framework for heavy-tailed spatial modelling and inference**

[![R](https://img.shields.io/badge/R-4.0%2B-276DC3?logo=r)](https://www.r-project.org/)
[![Statistics](https://img.shields.io/badge/Field-Spatial%20Statistics-2E8B57)]()
[![Method](https://img.shields.io/badge/Method-Monte%20Carlo%20EM-blueviolet)]()
[![Status](https://img.shields.io/badge/Status-Research%20Project-orange)]()
[![License](https://img.shields.io/badge/License-To%20be%20specified-lightgrey)]()

</div>

---

## 📖 About the project

Gaussian spatial autoregressive models may be inadequate when spatial data exhibit heavy-tailed behaviour, extreme observations and substantial variability.

This project introduces a general family of **Sub-Gaussian Stable (SGS) spatial models**, providing a flexible alternative to classical Gaussian spatial specifications.

The proposed framework combines:

- 🧩 General nesting structures for spatial econometric models.
- ⚙️ Monte Carlo Expectation-Conditional Maximisation (MCEM) estimation.
- 📊 Bayesian spatial models for disease mapping.
- 🎯 Elastic-Net regularization for direct and spillover effects.
- 🔬 Reproducible simulation studies and real-data applications.

The framework accommodates heavy-tailed spatial dependence while retaining a unified statistical structure.

## 🧩 Main methodological contributions

### 1. General SGS spatial nesting structure

We develop a general spatial specification based on Sub-Gaussian Stable innovations, encompassing several classical spatial econometric models:

| Model | Description |
|:---|:---|
| SAR | Spatial Autoregressive Model |
| SEM | Spatial Error Model |
| SDM | Spatial Durbin Model |
| SDEM | Spatial Durbin Error Model |
| SAC | Spatial Autoregressive Combined Model |

### 2. ⚙️ Monte Carlo EM estimation

We develop a Monte Carlo Expectation-Conditional Maximisation algorithm for parameter estimation.

The proposed computational strategy features:

- A latent-variable representation of Sub-Gaussian Stable distributions.
- A one-dimensional importance sampling procedure in the expectation step.
- Estimation with replication-specific covariates.
- Accommodation of location-specific effects.

### 3. 🏥 Bayesian spatial disease mapping

We extend the SGS framework to Bayesian Poisson spatial models, including:

- Bayesian Poisson SAR models.
- Bayesian Poisson Spatial Durbin models.
- Sub-Gaussian Stable spatial random effects.
- Elastic-Net priors for direct and spillover coefficients.
- Metropolis-within-Gibbs posterior sampling.

### 4. 🎯 Regularization

Elastic-Net priors provide a flexible approach to regularizing spatial regression coefficients, accounting for both variable selection and coefficient shrinkage.

## 🧪 Simulation studies

Monte Carlo experiments investigate:

- Parameter estimation accuracy.
- Finite-sample performance.
- Robustness under heavy-tailed distributions.
- Comparison with Gaussian maximum likelihood estimation.
- Sensitivity to the stability index.

The experiments illustrate the benefits of the SGS specification when Gaussian assumptions are inadequate.

## 🌐 Empirical applications

The proposed methodology is illustrated through several spatial datasets.

### 📈 Spatial panel data

- 🌍 COVID-19 incidence across Africa.
- 🇪🇺 COVID-19 incidence across Europe.
- 🌎 COVID-19 incidence across the Americas.
- 🇺🇸 Output growth across the United States.

The estimated stability indices range between **1.75 and 1.85**, indicating substantial departures from Gaussian behaviour.

### 🏥 Bayesian disease mapping

- 🏴 Scottish lip cancer data.
- 🇫🇷 Infectious disease counts across the 17 communes of Mayotte.

For these disease mapping applications, the stability index is not identifiable. Nevertheless, the resulting Bayesian risk classifications remain robust to the assumed tail index.

## 📂 Repository structure

```text
sub-gaussian-stable-spatial-model/
│
├── R/
│   ├── spatial_models.R
│   ├── em_estimation.R
│   ├── bayesian_estimation.R
│   └── elastic_net.R
│
├── data/
│   ├── raw/
│   └── processed/
│
├── simulations/
│   ├── data_generation.R
│   ├── estimation_experiments.R
│   └── performance_comparison.R
│
├── applications/
│   ├── covid19/
│   ├── us_growth/
│   ├── scottish_lip_cancer/
│   └── mayotte/
│
├── results/
│   ├── tables/
│   └── figures/
│
├── README.Rmd
├── README.md
├── CITATION.cff
└── LICENSE
```

## 🚀 Getting started

### Requirements

The computational framework is primarily developed in R.

Install R from:

https://cran.r-project.org/

### Installation

Clone the repository:

```bash
git clone https://github.com/smanouab/sub-gaussian-stable-spatial-model.git
cd sub-gaussian-stable-spatial-model
```

Load the project in R or RStudio.

### Reproducibility

The scripts will provide the necessary procedures for:

1. Generating Sub-Gaussian Stable spatial data.
2. Fitting general nested SGS spatial models.
3. Performing Monte Carlo EM estimation.
4. Running Bayesian spatial disease mapping.
5. Evaluating regularization and predictive performance.

*Detailed usage instructions and reproducible examples will be added as the software implementation is finalized.*

## 👥 Authors and affiliations

**Solym M. Manou-Abi**<sup>a,c,*</sup>  
School of Engineering ENSAR, Laboratoire de Mathématiques et Applications, UMR CNRS 7348, Université de Poitiers, France.

**Nicodème Atchade**<sup>b,c,d</sup>  
National Higher School of Mathematical Engineering and Modeling, University of Abomey-Calavi, Benin.

**Marie Claire Ayecoro**<sup>b,c</sup>  
National Higher School of Mathematical Engineering and Modeling, University of Abomey-Calavi, Benin.

**Penouel Kpatinvo**<sup>b,c</sup>  
National Higher School of Mathematical Engineering and Modeling, University of Abomey-Calavi, Benin.

<sup>a</sup> Université de Poitiers, France.  
<sup>b</sup> University of Abomey-Calavi, Benin.  
<sup>c</sup> Diasporeines Africa, France.  
<sup>d</sup> International Chair in Mathematical Physics and Applications (ICMPA, UNESCO Chair), University of Abomey-Calavi, Benin.

## 📚 Associated research paper

**Sub-Gaussian Stable Spatial Modelling: General Nesting Structures, EM Estimation and Regularization**

Solym M. Manou-Abi, Nicodème Atchade, Marie Claire Ayecoro and Penouel Kpatinvo.

*Spatial Statistics* — manuscript prepared for submission.

## 📖 Citation

If you use this repository in your research, please cite the associated paper:

```bibtex
@article{manouabi_subgaussian_spatial,
  title   = {Sub-Gaussian Stable Spatial Modelling:
             General Nesting Structures, EM Estimation
             and Regularization},
  author  = {Manou-Abi, Solym M. and
             Atchade, Nicodème and
             Ayecoro, Marie Claire and
             Kpatinvo, Penouel},
  journal = {Spatial Statistics},
  year    = {2026},
  note    = {Manuscript}
}
```

## 📜 License

The license will be specified before the public release of the software.

## 🤝 Acknowledgements

We acknowledge the contributions of all collaborators involved in the development of this research and the institutions supporting this work.

---

<div align="center">

### ⭐ Advancing spatial statistics beyond Gaussian assumptions

**Heavy tails • Spatial dependence • Bayesian inference • Computational statistics**

*© 2026 — Sub-Gaussian Stable Spatial Modelling Research Project*

</div>
