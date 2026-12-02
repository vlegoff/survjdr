# survjdr
 
Multi-omics survival learners for [mlr3proba](https://mlr3proba.mlr-org.com).
 
survjdr provides survival learners that combine several data blocks (e.g.
clinical variables and omics layers) through **joint dimension reduction
(JDR)** methods such as JIVE, MOFA, RGCCA or NMF, followed by a penalized Cox
model. They are the custom learners used in the benchmark described in
<https://arxiv.org/abs/2611.32382> (code:
[MultiOBenchmark](https://github.com/vlegoff/MultiOBenchmark)), which is run
with [benchbatch](https://github.com/vlegoff/benchbatch).
 
## Installation
 
```r
# install.packages("remotes")
remotes::install_github("vlegoff/survjdr")
```
 
Core dependencies: `mlr3`, `mlr3proba`, `mlr3extralearners`, `paradox`,
`R6`, `glmnet`, `survival`, `survAUC`, `SurvMetrics`, `caret`, `data.table`.
Each learner additionally needs the package implementing its method (see the
tables below); these are only needed for the learners you actually use.
 
## How the learners work
 
Most learners (all those inheriting from `LearnerSeqMod`) follow the same
sequential scheme:
 
1. **Block splitting.** The task's features are split into blocks according
   to the **suffix of their column names**: a feature belongs to block `b`
   if its name ends with `_b` (e.g. `TP53_mrna` belongs to block `mrna`,
   `age_clinical` to block `clinical`). The blocks to use are given by the
   `blocks` hyperparameter.
2. **Joint dimension reduction.** A method-specific step learns a
   low-dimensional latent representation shared across the blocks.
3. **Cox model on the latent space.** A ridge Cox model
   (`glmnet`, `alpha = 0`) is fitted on the latent components. If
   `clinical_fav = TRUE`, the `clinical` block is not reduced but appended
   as is to the latent space (so `"clinical"` must not also be listed in
   `blocks`).
4. **Lambda selection by internal CV.** The ridge penalty is chosen by an
   internal cross-validation (`nfolds` folds, `nlambdas` values) in which the
   JDR step is refitted on each training fold. The selection criterion is set
   by `CV_measure`.
5. **Prediction.** New samples are projected on the latent space learned at
   training time, and the learner returns `crank`, `lp` and `distr`
   predictions.
> **Data requirement:** feature names must end with `_<blockname>`, and
> clinical variables with `_clinical`.
 
### Hyperparameters shared by all `LearnerSeqMod` learners
 
| Parameter | Description |
|-----------|-------------|
| `blocks` | Character vector of block names to integrate (matched against feature-name suffixes) |
| `clinical_fav` | Add the `clinical` block directly to the latent space (default `TRUE`) |
| `nfolds` | Number of folds of the internal CV (default 10) |
| `nlambdas` | Length of the lambda sequence (default 100) |
| `CV_measure` | Criterion for choosing lambda: `"cindex"` (default), `"ibs"`, `"ibsRR"`, `"auc"`, `"C"`, `"deviance"`, `"basic"`, `"V&VH"` or `"linpred"` |
| `cv_save_path` | If set, a directory where the internal CV results (lambda grid, CV scores, coefficients) are saved as `.rds` files at prediction time |
| `seed` | Seed for the internal CV (default `NULL`) |
 
Method-specific hyperparameters are listed in each learner's `param_set`,
e.g. `LearnerSurvJIVE$new()$param_set`.
 
## Available learners
 
### Two-stage learners (JDR + ridge Cox)
 
| Class | Id | Method | Main method-specific parameters | Underlying package |
|-------|----|--------|---------------------------------|--------------------|
| `LearnerSurvJIVE` | `surv.jive` | JIVE (joint and individual variation explained) | `rankJ`, `rankA` | `r.jive` |
| `LearnerSurvSJIVE` | `surv.sjive` | Supervised JIVE | `rankJ`, `rankA`, `eta`, `max.iter` | `sup.r.jive` |
| `LearnerSurvMOFA` | `surv.mofa` | MOFA (multi-omics factor analysis) | `num_factors`, `hvg`, `likelihoods`, `convergence_mode`, `iter` | `MOFA2` (+ `reticulate`) |
| `LearnerSurvMCIA` | `surv.omicade4` | MCIA (multiple co-inertia analysis) | `cia.nf`, `pred_mode` | `omicade4` |
| `LearnerSurvNMF` | `surv.nmf` | NMF on min-max normalized blocks | `k`, `n.ini`, `maxiter`, `weights` | `NMF` |
| `LearnerSurvNMF` (in `learner_intnmf_surv.R`) | `surv.intnmf` | IntNMF (integrative NMF) | `k`, `n.ini`, `maxiter`, `weights` | `IntNMF` |
| `LearnerSurvRGCCA` | `surv.rgcca` | RGCCA (regularized generalized CCA) | `tau`, `ncomp`, `scheme`, `init`, `supervised`, `supervised_mode` | `RGCCA` |
| `LearnerSurvSGCCA` | `surv.sgcca` | SGCCA (sparse GCCA) | `sparsity`, `ncomp`, `scheme`, `supervised` | `RGCCA` |
| `LearnerSurvRGCCA` (in `learner_netsgcca.R`) | `surv.netsgcca` | Sparse GCCA with graph Laplacians | `graph_laplacians`, `sparsity`, `lambda`, `ncomp`, `scheme` | `RGCCA` |
| `LearnerSurvPCAJ` | `surv.pca_joint` | PCA on the concatenation of all blocks | `rankJ`, `center`, `scale`, `norm` | `ade4` |
| `LearnerSurvPCAI` | `surv.pca_indiv` | PCA on individual blocks | `rankA`, `center`, `scale`, `norm` | `ade4` |
| `LearnertFOBI` | `surv.tFOBI` | Tensor PCA + tensor ICA (tFOBI / tJADE) | `rankPCA`, `tICA` | `tensorBSS` |
 
### Single-stage learners
 
These do not use the two-stage scheme; they fit one penalized Cox model on the
original features.
 
| Class | Id | Method | Main parameters | Underlying package |
|-------|----|--------|-----------------|--------------------|
| `LearnerSurvIPF` | `surv.ipflasso` | IPF-lasso (block-wise penalty factors) | `blocks`, `alpha`, `nfolds`, `ncv`, `standardize` | `ipflasso` |
| `LearnerSurvCVPrioritylasso` | `surv.cv_prioritylasso` | Priority-Lasso | `lambda.type`, `nfolds`, `alpha`, `block1.penalization`, `clinical_favoring` | `prioritylasso` |
| `LearnerSurvBlockForest` | `surv.blockforest` | BlockForest | `block.method`, `num.trees`, `mtry`, `nsets`, `num.trees.pre`, `splitrule`, `always.select.block` | `blockForest` |
 
For `prioritylasso`, blocks are detected automatically from the feature-name
suffixes and their priority order is determined from the data.
 
## Usage
 
```r
library(mlr3)
library(mlr3proba)
library(survjdr)
 
# `task` is a survival task whose feature names end with _<block>,
# e.g. "GENE1_mrna", "GENE2_mrna", "cg0001_methyl", "age_clinical"
learner = lrn(
  "surv.jive",
  blocks = c("mrna", "methyl"),
  clinical_fav = TRUE,
  rankJ = 2L,
  rankA = 2L,
  CV_measure = "cindex",
  nfolds = 5L,
  seed = 1L
)
 
learner$train(task)
pred = learner$predict(task)
pred$score(msr("surv.cindex"))
```
 
### Use in a benchbatch benchmark
 
In the `config.R` read by `benchbatch::parse_learners()`:
 
```r
library(survjdr)
 
task_type = "survival"
 
learners = list(
    LearnerSurvRGCCA$new(),
    LearnerSurvJIVE$new()
)
```
 
Make sure `survjdr` and the packages implementing the chosen methods are
installed on every machine or cluster node that runs the jobs, since each
batchtools job runs in a fresh R session. In [MultiOBenchmark](https://github.com/vlegoff/MultiOBenchmark),
this is solved using a conda environment.
 
## Adding a new JDR learner
 
Inherit from `LearnerSeqMod` and implement two private methods:
 
```r
LearnerSurvMyMethod = R6::R6Class("LearnerSurvMyMethod",
  inherit = LearnerSeqMod,
  public = list(
    initialize = function() {
      param_set = ps(
        # mandatory parameters (checked by LearnerSeqMod):
        blocks=p_uty(tags=c("train", "predict")),
        clinical_fav=p_lgl(default=TRUE, tags=c("train", "predict")),
        nfolds=p_int(1L, default=10L, tags="train"),
        nlambdas=p_int(10L, 1000L, default=100L, tags="train"),
        CV_measure=p_fct(c("cindex", "ibs", "ibsRR", "auc", "C", "deviance",
                           "basic", "V&VH", "linpred"),
                         default="cindex", tags="train"),
        cv_save_path=p_uty(default=NULL, tags="predict"),
        seed=p_int(0L, special_vals=list(NULL), default=NULL, tags="train")
        # ... plus your method-specific parameters
      )
      param_set$values = param_set$default
      super$initialize(id="surv.mymethod", packages="mypackage",
        feature_types=c("integer", "numeric", "factor"),
        predict_types=c("crank", "lp", "distr"), param_set=param_set)
    }
  ),
  private = list(
    # x: named list of block matrices (samples x features); y: Surv object.
    # Return the latent space `x` (samples x components) and any object
    # `jdr` needed later to project new data.
    train_jdr = function(x, y, pars) {
      list(x=latent, jdr=fitted_object)
    },
    # newx: named list of block matrices. Return list(x=latent_new).
    predict_jdr = function(newx, jdr, pars) {
      list(x=latent_new)
    }
  )
)
```
