source("R/load.R")
source("tests/reference.R")
checks <- 0L
test <- function(label, ok) {
  if (!isTRUE(ok)) stop("FAIL: ", label)
  cat("ok  ", label, "\n", sep = "")
  checks <<- checks + 1L
}
raises <- function(expr, message) identical(tryCatch({ force(expr); "" }, error=conditionMessage), message)
p <- simulate_panel()
x <- p$counts
m <- p$metadata
z <- analyse_panel(x,m)
test("seed replay", identical(p,simulate_panel()))
test("alternate seed", !identical(p,simulate_panel(118L)))
test("exact cell accounting", z$qc["excluded"]==2 && sum(z$qc[2:3])==ncol(x))
test("pair eligibility", all(z$results$pairs==12L) && nrow(z$results)==8L)
test("metadata permutation", identical(z,analyse_panel(x,m[rev(seq_len(nrow(m))),])))
v <- analyse_panel(x[,rev(seq_len(ncol(x)))],m)
test("matrix permutation", isTRUE(all.equal(v$results,z$results,tolerance=1e-12)))
oracle <- dense_truth(p)
test("independent dense oracle", isTRUE(all.equal(z$results[names(oracle)], oracle,tolerance=1e-12)))
test("duplicate key", raises(analyse_panel(x,rbind(m,m[1,])), "BARCODE_KEY"))
test("mismatch", raises(analyse_panel(x,m[-1,]), "BARCODE_MISMATCH"))
test("missing schema", raises(analyse_panel(x,m[-match("cell_id",names(m))]), "MISSING_FIELD"))
test("absent gene", raises(analyse_panel(x,m,"G999"), "GENE_KEY"))
test("condition conflict", raises(analyse_panel(x,transform(m,arm=replace(arm,1,"C"))), "DONOR_ARM_CONFLICT"))
test("unknown annotation", raises(analyse_panel(x,transform(m,state=replace(state,1,"x"))), "UNKNOWN_STATE"))
y <- x
y@x[1] <- -1
test("negative count", raises(analyse_panel(y,m),"INVALID_COUNT"))
y@x[1] <- Inf
test("non-finite count", raises(analyse_panel(y,m),"INVALID_COUNT"))
test("no depth", raises(analyse_panel(x*0,m),"NO_POSITIVE_LIBRARY"))
test("all zeros", identical(rank_summary(rep(0,5)),list(p=1,method="all_zero")))
test("absolute rank ties", rank_summary(c(-2,2,3))$method=="approximation")
test("exact branch", rank_summary(c(-1,2,4))$method=="exact")
test("zero difference", rank_summary(c(0,-2,3))$method=="approximation")
# Known answer: three pairs, exactly twenty cells per side. The background gene sets depth.
u <- data.frame(donor=rep(LETTERS[1:3],each=40), arm="A",segment="PT",
                state=rep(rep(c("baseline","adaptive"),each=20),3), cell_id=paste0("X",1:120))
w <- as.numeric(u$state!="baseline")
mat <- Matrix(rbind(G001=w,G002=0,BG=10-w), sparse=TRUE)
colnames(mat) <- u$cell_id
out <- analyse_panel(mat,u)$results
test("three pairs at threshold",all(out$pairs==3 & out$status=="OK"))
test("all genes in denominator", abs(out$expression[1]-log1p(1e5))<1e-12 && out$detection[1]==1)
test("one short stratum",all(analyse_panel(mat[,-1],u[-1,])$results$status=="TOO_FEW_DONORS"))
test("one side absent",all(analyse_panel(mat,transform(u,state="baseline"))$results$pairs==0))
test("insufficient pairs",all(is.na(analyse_panel(mat,u,min_pairs=4)$results$detection_p)))
cat(checks, "checks passed\n")
