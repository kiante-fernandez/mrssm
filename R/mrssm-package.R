#' mrssm: Multi-Response Sequential Sampling Models
#'
#' @description
#' \if{html}{\figure{logo.png}{options: style='float: right' alt='logo' width='120'}}
#'
#' Density and random generation functions for multi-response sequential
#' sampling models. In a multi-response task several of the alternatives are
#' selected in order, and each selection has a response time. The models are
#' races between accumulators, one per alternative: the multi-response racing
#' diffusion model ([MRRDM]) and the multi-response linear ballistic
#' accumulator ([MRLBA]). Other models can be built on them, with a drift rate
#' rule of your own (`drift_fun` of [dMRRDM()]) or an accumulator of your own
#' ([dMRrace()]). The likelihood is derived in the section "The likelihood"
#' of [MRRDM].
#'
#' @references
#' Fernandez, K. A., Callaway, F., Karmarkar, U. R., & Krajbich, I. A
#' multi-response sequential sampling model of the order and timing of
#' selections. Manuscript.
#'
#' @useDynLib mrssm, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @keywords internal
"_PACKAGE"
