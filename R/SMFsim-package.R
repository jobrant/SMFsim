# ggplot2 is imported whole: the plotting code uses dozens of its functions,
# and an importFrom() list that misses one fails only in batch runs, where
# ggplot2 is not attached.
#' @import data.table
#' @import ggplot2
#' @importFrom SMFnorm normalize_methylation_data find_shared_sites load_data
"_PACKAGE"

