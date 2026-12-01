


# dinucleotide shuffled 

shuffle_dinuc <- function(seq) {
  x <- strsplit(toupper(seq), "")[[1]]
  n <- length(x)
  if (n < 4) return(seq)
  
  # Adjacency list: for each base, the bases that follow it
  adj  <- split(x[-1], factor(x[-n], levels = unique(x)))
  last <- x[n]
  verts <- setdiff(names(adj)[lengths(adj) > 0], last)
  
  # Pick one "last exit" edge per vertex so they form a tree rooted at the last base
  repeat {
    le <- vapply(verts, function(v) {
      a <- adj[[v]]; a[sample.int(length(a), 1)]
    }, character(1))
    
    reaches_last <- vapply(verts, function(v) {
      cur <- v; steps <- 0
      while (cur != last && steps <= length(verts)) {
        cur <- le[[cur]]; steps <- steps + 1
      }
      cur == last
    }, logical(1))
    
    if (all(reaches_last)) break
  }
  
  # Shuffle remaining edges per vertex, putting the last-exit edge at the end
  new_adj <- lapply(names(adj), function(v) {
    a <- adj[[v]]
    if (length(a) == 0) return(a)
    if (v == last) return(a[sample.int(length(a))])
    rest <- a[-match(le[[v]], a)]
    if (length(rest) > 1) rest <- rest[sample.int(length(rest))]
    c(rest, le[[v]])
  })
  names(new_adj) <- names(adj)
  
  # Walk the graph
  ptr <- setNames(rep(1L, length(new_adj)), names(new_adj))
  out <- character(n)
  out[1] <- x[1]
  for (i in 2:n) {
    v <- out[i - 1]
    out[i] <- new_adj[[v]][ptr[[v]]]
    ptr[[v]] <- ptr[[v]] + 1L
  }
  paste(out, collapse = "")
}

# Check: dinucleotide counts are preserved
dinuc_counts <- function(s) {
  x <- strsplit(s, "")[[1]]
  table(paste0(x[-length(x)], x[-1]))
}


shuffle_with_complement <- function(seq, rna = grepl("U", toupper(seq))) {
  shuf <- shuffle_dinuc(seq)
  
  from <- if (rna) "ACGU" else "ACGT"
  to   <- if (rna) "UGCA" else "TGCA"
  comp <- chartr(from, to, shuf)  # other characters (e.g. N) are left unchanged
  
  list(
    shuffled           = shuf,
    complement         = comp,                                                 # aligned, 3'->5'
    reverse_complement = paste(rev(strsplit(comp, "")[[1]]), collapse = "")   # 5'->3'
  )
}


#  Gcn4 (1YSA)
set.seed(1)
s   <- "TTCCTATGACTCATCCAGTT"
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

# 1AAY
set.seed(1)
s   <- "AGCGTGGGCGT"
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

#1D66 
s   <- "CCGGAGGACAGTCCTCCGG"
set.seed(1)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

# 1A0A
s   <- "CTCACACGTGGGACTAG"
set.seed(1)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

# 1IGN
s   <- "CCGCACACCCACACACCAG"
set.seed(1)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

# 1ZME
s   <- "ACGGGAAGCCAACTCCG"
set.seed(1)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement


# 1LMB

s   <- "AATACCACTGGCGGTGATAT"
set.seed(1)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

# 3JSO

s   <- "TATACTGTATATATATACAGTA"
set.seed(1)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

# 3IV5

s   <- "AAATTTGTTTGAATTTTGAGCAAATTT"
set.seed(1)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

# 1CGP

s   <- "GCGAAAAGTGTGACATATGTCACACTTTTCG"
set.seed(1)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(2)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement

set.seed(3)
res <- shuffle_with_complement(s)
res$shuffled
res$reverse_complement


