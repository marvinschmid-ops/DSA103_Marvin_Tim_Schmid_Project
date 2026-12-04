################################################################################
#### Project: Metabolism traits
#### Title:   Function | Small function | Take most frequent string label
#### Author:  Tom Walker (thomas.walker@usys.ethz.ch)
#### Date:    19 August 2020
#### ---------------------------------------------------------------------------

take_most_common <- function(x){
  # count NAs in x
  countNAs <- sum(is.na(x))
  if(countNAs < length(x)){
    # table X
    tabledX <- table(x)
    # if not all equal or only one option, take most common
    if(var(tabledX) != 0 | length(tabledX) == 1){
      sortedNames <- x %>%
        # frequency table
        table %>%
        # sort, highest first, removing NAs
        sort(decreasing = T, na.last = T) %>%
        # return names
        names
      out <- sortedNames[1]
    } else{
      out <- NA
    } 
  } else{
    # otherwise give NA
    out <- NA
  }
  # return
  return(out)
}
