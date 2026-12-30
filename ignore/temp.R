x = rgamma(1e3, 1,2);hist(x)
min_size = min(x)
max_size = max(x)
binList = sapply(15:6, FUN = function(a){
  breaks = seq(min_size, max_size, length.out = a + 1)
  bins = cut(x, breaks = breaks, include.lowest = TRUE)
  zeros = !any(unname(table(bins)) == 0)
  negative = all(diff(unname(table(bins))) < 0)
  return(data.frame(zeros = list(zeros),
                    negative = list(negative)))
})

suppressWarnings(if(all((15:6)[apply(binList,2, function(x) all(x))])){
  b = 6
} else{
  b = (15:6)[which.max(apply(binList,2, function(x) all(x)))]
})
breaks = seq(min_size, max_size, length.out = b+1)
bins = cut(x, breaks = breaks, include.lowest = TRUE)

binWidthsDf = get_bin_widths(levels(bins))

# use Methods to determine optimal bin widths from https://en.wikipedia.org/wiki/Sturges's_rule


##

sf_prod.sample = function(df, cpi = NULL){
  sfTab = data.frame(matrix(NA_real_, (nrow(df)+1), 7))
  sfTab[,1] <- c(df[["density"]],NA) #density
  sfTab[,2] <- c(df[["mass"]],NA) #mass
  sfTab[,3] <- c(NA, diff(sfTab[,1]*-1)) # density loss
  sfTab[nrow(sfTab),3] <- sfTab[(nrow(sfTab)-1),1] # density loss, last column
  sfTab[,4] <- sfTab[,1] * sfTab[,2] #biomass
  sfTab[,5] <- stats::filter(sfTab[,2], c(1,1)/2, sides = 1) #mass at loss
  sfTab[nrow(sfTab),5] <- sfTab[(nrow(sfTab)-1),2] #mass at loss, last column
  sfTab[,6] <- sfTab[,5] * sfTab[,3] #biomass loss
  sfTab[,7] <- sfTab[,6] * (nrow(sfTab)-1) #multiply by size classes
  if(sfTab[2,7] < 0) sfTab[2,7] <- 0
  P.uncorr.samp <- sum(sfTab[,7], na.rm = TRUE)
  if(cpi < 12){cpi.corr = 12/cpi} else{cpi.corr = 365/cpi}
  P.corr.samp <- P.uncorr.samp * cpi.corr
  return(list(P.uncorr.samp = P.uncorr.samp,
              P.corr.samp = P.corr.samp))

}

x = data.frame(density = c(706.0, 848,118,46,4,0.3),
               mass = c(0.001,0.02,0.08,0.18,0.35,0.52))

y = data.frame(density = c(1554,164,4.3),
                   mass = c(0.0105,0.13,0.435))
sf_prod.sample(df = x, cpi = 5)

sf_prod.sample(df = y, cpi = 5)
