\name{splice_classifier}
\alias{splice_classifier}
\alias{merge_splice_features}
\title{Combine splice features and evaluate high versus low inclusion}
\description{Join feature blocks by event ID and evaluate binary classifiers
using held-out genes.}
\usage{
merge_splice_features(tables)

splice_classifier(high, low, output_dir = NULL, algorithm = c("RF", "SVM", "KNN"),
                  folds = 5L, grid = NULL, inner_folds = 3L, balance = TRUE,
                  permutations = 1L, seed = 42L)
}
\arguments{
  \item{tables}{Named list of data frames or CSV paths. Each has a unique
  \code{event_id} column first and numeric predictors. All ID sets must match.}
  \item{high, low}{Data frames or CSV paths for disjoint high and low PSI sets
  of one event type and condition. Use the same predictors in both sets.
  Do not include PSI, outcome-derived variables or identifiers as predictors.}
  \item{output_dir}{Optional new directory for CSV results and plots.}
  \item{algorithm}{Random forest via randomForest, radial SVM via e1071,
  or Euclidean nearest neighbours via FNN. Install the chosen backend.}
  \item{folds, inner_folds}{Outer evaluation folds and inner tuning folds.
  Both labels must have at least that many distinct genes at each split.}
  \item{grid}{Optional data frame of candidate parameters, one row per combination.
  RF supports ntree (65), nodesize (5), mtry (floor of square root of feature
  count, capped at available features). SVM supports cost (1) and gamma
  (inverse feature count). KNN supports k (5).}
  \item{balance}{Downsample only the training partition to equal class counts.}
  \item{permutations}{Shuffles per held-out predictor and fold, zero to disable.}
  \item{seed}{Integer seed for reproducible folds and fits.}
}
\details{
Gene IDs preceding the semicolon stay together. Non-finite values are treated
as missing. Median imputation, removal of constant or entirely missing columns
and standardization are fitted on training rows only. With multiple candidates
the highest mean inner-fold AUC selects parameters separately per outer fold.
The positive class is high PSI. Scores are vote fractions or logistic transforms
of signed SVM margins, not calibrated probabilities. The decision threshold is
0.5, inclusive. Permutation importance is mean held-out AUC decrease; unused
predictors contribute zero to that fold. This is evaluation, not a deployment fit.
}
\value{
\code{merge_splice_features} returns a data frame in the first table's order,
with predictor names prefixed by block labels. \code{splice_classifier}
invisibly returns summary, metrics, tuning, predictions and importance tables.
Fold means weight folds equally. Pooled AUC uses all out-of-fold scores.
}
\examples{
d <- data.frame(event_id = paste0(1:30, ";SE:chr1:120-200:220-300:+"),
                score = seq_len(30))
x <- merge_splice_features(list(ss = d))
if (requireNamespace("FNN", quietly = TRUE)) {
    fit <- splice_classifier(x[16:30, ], x[1:15, ], algorithm = "KNN")
    print(fit$summary)
}
}
