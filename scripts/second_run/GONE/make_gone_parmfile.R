p <- c("AFK.hatchery.contemporary",
       "AFK.hatchery.historical",
       "CanneryCreek.hatchery.contemporary",
       "DuckRiver.natural.contemporary",
       "DuckRiver.natural.historical",
       "GregorieffCreek.natural.historical",
       "HoganBayCreek.hatchery.contemporary",
       "HoganBayCreek.natural.contemporary",
       "SpringCreek.natural.contemporary",
       "StockdaleCreek.hatchery.contemporary",
       "StockdaleCreek.natural.contemporary",
       "VFDA.hatchery.contemporary",
       "VFDA.hatchery.historical")

seeds <- 162514:(162514+99)
seeds <- rep(seeds, length.out = 100*length(p))

p <- data.frame(rep(p, each = 100), seeds, "location.origin.time_point")
write.table(p, "gone_parmfile.txt", row.names = F, col.names = F, sep = "\t", quote = F)


p <- c("hatchery.contemporary",
       "hatchery.historical",
       "natural.contemporary",
       "natural.historical")

seeds <- 162514:(162514+99)
seeds <- rep(seeds, length.out = 100*length(p))

p <- data.frame(rep(p, each = 100), seeds, "origin.time_point")
write.table(p, "gone_parmfile_merged.txt", row.names = F, col.names = F, sep = "\t", quote = F)
