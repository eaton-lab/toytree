# Run from repository root. Fixtures use equal-cost, unordered USER states;
# parsimony(method='sankoff') and CI/RI score hard polytomies directly.
suppressPackageStartupMessages(library(ape))
suppressPackageStartupMessages(library(phangorn))
out <- 'validation/pcm_inference/fixtures'
trees <- c(binary='((a,b),(c,d));', asymmetric='(a,(b,(c,d)));',
           star='(a,b,c,d);', multifurcating='((a,b),c,d);',
           nonultrametric='((a:1,b:3):2,(c:2,d:4):5);')
patterns <- c(clustered='AABB', interleaved='ABAB', three_states='AABC',
              constant='AAAA', singleton='AAAB', all_distinct='ABCD')
values <- list(); traits <- list(); shapes <- list()
for (shape in names(trees)) {
    tree <- read.tree(text=trees[[shape]])
    for (pattern in names(patterns)) {
        id <- paste(shape, pattern, sep='/')
        states <- strsplit(patterns[[pattern]], '')[[1]]
        names(states) <- c('a','b','c','d')
        matrix <- matrix(states[tree$tip.label], ncol=1,
                         dimnames=list(tree$tip.label, 'trait'))
        data <- phyDat(matrix, type='USER', levels=c('A','B','C','D'))
        s <- parsimony(tree, data, method='sankoff')
        ci <- CI(tree, data); ri <- RI(tree, data)
        values[[id]] <- data.frame(case=id, score=s, CI=ci, RI=ri, RCI=ci*ri)
        traits[[id]] <- data.frame(case=id, tip=names(states), state=unname(states))
        shapes[[id]] <- data.frame(case=id, newick=trees[[shape]])
    }
}
write.csv(do.call(rbind, values), file.path(out, 'r_parsimony_values.csv'), row.names=FALSE, na='NaN')
write.csv(do.call(rbind, traits), file.path(out, 'r_parsimony_traits.csv'), row.names=FALSE)
write.csv(do.call(rbind, shapes), file.path(out, 'r_parsimony_trees.csv'), row.names=FALSE)
write.csv(data.frame(package=c('R','ape','phangorn'), version=c(as.character(getRversion()), as.character(packageVersion('ape')), as.character(packageVersion('phangorn')))), file.path(out, 'r_parsimony_versions.csv'), row.names=FALSE)
