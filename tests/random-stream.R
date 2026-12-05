library(PathwiseRL)

# NumPy default_rng(209101).standard_normal((999, 78)), in draw order.
multipliers <- PathwiseRL:::.empirical_normals(209101, 999L, 78L)
selected <- c(t(multipliers))[c(1L, 78L, 79L, 38468L, 77922L)]
expected <- c(-0.08540638829149143, 1.509122300523322, -0.9341411161695093,
              0.5365890337606063, 1.3310150897734974)
stopifnot(max(abs(selected - expected)) < 1e-14)

# Two children of NumPy SeedSequence(3200000000).spawn(7). The two
# bounded draws consume opposite halves of a single PCG64 word.
draw <- function(child) {
    stream <- PathwiseRL:::.np_stream(3200000000, child)
    c(PathwiseRL:::.np_uniform(stream, 1L), PathwiseRL:::.np_bounded(stream, 13L),
      PathwiseRL:::.np_bounded(stream, 13L), PathwiseRL:::.np_normal(stream, 1L))
}
stopifnot(max(abs(draw(0L) - c(0.12371037112097272, 12, 3, 0.9344505864572614))) < 1e-14,
          max(abs(draw(6L) - c(0.8679440897204602, 2, 1, -2.0439936763609614))) < 1e-14)
