# Package index

## Big Data

Real world big data

- [`Electric_consumption`](Electric_consumption.md) : Electric
  consumption data
- [`One_million_songs`](One_million_songs.md) : One million songs data
- [`Skin_segmentation`](Skin_segmentation.md) : Skin segmentation data

## Generate Big Data

Simulating big data under different conditions

- [`GenGLMdata()`](GenGLMdata.md) : Generate data for Generalised Linear
  Models
- [`GenModelMissGLMdata()`](GenModelMissGLMdata.md) : Generate data for
  Generalised Linear Models under model misspecification scenario

## Subsampling

Model based Subsampling Algorithms

- [`AoptimalGauLMSub()`](AoptimalGauLMSub.md) : A-optimality criteria
  based subsampling under Gaussian Linear Models
- [`LCCsampling()`](LCCsampling.md) : Local case control sampling for
  logistic regression
- [`ALoptimalGLMSub()`](ALoptimalGLMSub.md) : A- and L-optimality
  criteria based subsampling under Generalised Linear Models
- [`LeverageSampling()`](LeverageSampling.md) : Basic and shrinkage
  leverage sampling for Generalised Linear Models
- [`AoptimalMCGLMSub()`](AoptimalMCGLMSub.md) : A-optimality criteria
  based subsampling under measurement constraints for Generalised Linear
  Models

## Model Robust Subsampling Algorithm

Subsampling algorithms when a set of models is considered to describe
the big data

- [`modelRobustLinSub()`](modelRobustLinSub.md) : Model robust optimal
  subsampling for A- and L- optimality criteria under linear regression
- [`modelRobustLogSub()`](modelRobustLogSub.md) : Model robust optimal
  subsampling for A- and L- optimality criteria under logistic
  regression
- [`modelRobustPoiSub()`](modelRobustPoiSub.md) : Model robust optimal
  subsampling for A- and L- optimality criteria under Poisson regression

## Model Misspecified Subsampling

Subsampling algorithms under a potentially misspecified model

- [`modelMissLinSub()`](modelMissLinSub.md) : Subsampling under linear
  regression for a potentially misspecified model
- [`modelMissLogSub()`](modelMissLogSub.md) : Subsampling under logistic
  regression for a potentially misspecified model
- [`modelMissPoiSub()`](modelMissPoiSub.md) : Subsampling under Poisson
  regression for a potentially misspecified model

## Supporting Functions

Functions to plot the results from the outputs

- [`plot_Beta()`](plot_Beta.md) : Plotting model parameter outputs after
  subsampling
- [`plot_AMSE()`](plot_AMSE.md) : Plotting AMSE outputs for the samples
  under model misspecification
