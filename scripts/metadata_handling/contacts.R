library(data.table)
d <- fread("data/metadata/second_round_meta.txt")

contacts <- d[,.(Contact, Observer, State, AreaReserve, Station)]

contacts[Observer == "", Observer := Contact]

tab <- as.data.frame(table(contacts[Contact != "",.(Contact, State, AreaReserve, Station)]))
tab <- tab[tab$Freq != 0,]

fwrite(tab, "data/metadata/contacts.txt", sep = "\t")
