
rm(list = ls())
library(dplyr)


# #
# # read files----
population <- read.csv("input/base/population")
contact <- read.csv("input/base/contact", header = FALSE)
birthrate <- read.csv("input/base/birthrate")
mortalityrate <- read.csv("input/base/mortalityrate")
detection <- read.csv("input/base/detection")
target_incidence <- read.csv("input/target/incidence")
target_mortality <- read.csv("input/target/mortality")
target_scTB <- read.csv("input/target/subclinical")
target_population_total <- read.csv("input/target/population")
target_population_g1 <- read.csv("input/target/population_g1")
target_population_g2 <- read.csv("input/target/population_g2")
target_population_g3 <- read.csv("input/target/population_g3")


# function ----

model_base <- function(unfixed_para,mss_selec,it){ # 
  # parameters ---- 
  agegroups <- 101
  ## fixed parameters ----
  fastclearance <- 0.0000014 / 12.0
  slowclearance <- 0.033 / 12.0
  fastreactivation_base <- 0.0087 / 12.0
  slowreactivation_base <- 0.002 / 12.0
  
  # varied parameters 
  stabilisation <- rep(0,agegroups)
  stabilisation[1:15] <- unfixed_para$stabilisation[1]/12
  stabilisation[16:65] <- unfixed_para$stabilisation[2]/12
  stabilisation[66:agegroups] <- unfixed_para$stabilisation[3]/12
  
  fastreactivation <- rep(0, agegroups)
  fastreactivation[1:15] <- unfixed_para$scalefastreactivation[1] * fastreactivation_base  # 0-14
  fastreactivation[16:65] <- unfixed_para$scalefastreactivation[2] * fastreactivation_base  # 15-64
  fastreactivation[66:agegroups] <- unfixed_para$scalefastreactivation[3] * fastreactivation_base  # 65+
  
  slowreactivation <- rep(0, agegroups)
  slowreactivation[1:15] <- unfixed_para$scaleslowreactivation[1] * slowreactivation_base  # 0-14
  slowreactivation[16:65] <- unfixed_para$scaleslowreactivation[2] * slowreactivation_base  # 15-64
  slowreactivation[66:agegroups] <- unfixed_para$scaleslowreactivation[3] * slowreactivation_base  # 65+
  
  gamma <- rep(0,agegroups)
  gamma[1:55] <- unfixed_para$gamma[1]/12
  gamma[56:65] <- (unfixed_para$gamma[1]+unfixed_para$gamma[2])*0.5/12
  gamma[66:agegroups] <- unfixed_para$gamma[2]/12
  
  relapse <- rep(0, agegroups)
  relapse[1:15] <- unfixed_para$relapse[1] / 12  # 0-14
  relapse[16:65] <- unfixed_para$relapse[2] / 12  # 15-64
  relapse[66:agegroups] <- unfixed_para$relapse[3] / 12  # 65+
  
  
  allcausemortalityrate <- matrix(0, nrow = 101, ncol = agegroups)
  for (year in 1:101) {
    age_group_idx <- floor((0:(agegroups-1)) / 5) + 1
    for (j in 1:15) {
      allcausemortalityrate[year, j] <- unfixed_para$scaleallcausemortality[1] * mortalityrate[year, age_group_idx[j]+1] / 12
    }
    for (j in 16:65) {
      allcausemortalityrate[year, j] <- unfixed_para$scaleallcausemortality[2] * mortalityrate[year, age_group_idx[j]+1] / 12
    }
    for (j in 66:agegroups) {
      allcausemortalityrate[year, j] <- unfixed_para$scaleallcausemortality[3] * mortalityrate[year, age_group_idx[j]+1] / 12
    }
    
  }
  
  
  infectiousactivecase <- rep(0, agegroups)
  infectiousactivecase[1:15] <- unfixed_para$infectiousactivecase[1]  # 0-14
  infectiousactivecase[16:65] <- unfixed_para$infectiousactivecase[2]  # 15-64
  infectiousactivecase[66:agegroups] <- unfixed_para$infectiousactivecase[3]  # 65+
  
  protectreinfection <- rep(0, agegroups)
  protectreinfection[1:65] <- unfixed_para$protectionreinfection[1]  # 0-64
  protectreinfection[66:agegroups] <- unfixed_para$protectionreinfection[2]  # 65+
  
  # smear-positive pulmonary tuberculosis mortality rate, year to month
  infectiousuntreatedtb <- rep(0, agegroups)
  tbrate1 <- 0.389
  infectiousuntreatedtb[1:15] <- unfixed_para$scaleinfectiousage[1] * unfixed_para$scaleinfectiousoverall * tbrate1 / 12
  infectiousuntreatedtb[16:65] <- unfixed_para$scaleinfectiousage[2] * unfixed_para$scaleinfectiousoverall * tbrate1 / 12
  infectiousuntreatedtb[66:agegroups] <- unfixed_para$scaleinfectiousage[3] * unfixed_para$scaleinfectiousoverall * tbrate1 / 12
  
  # smear-negative and extra-pulmonary tuberculosis mortality rate, year to month
  noninfectiousuntreatedtb <- rep(0, agegroups)
  tbrate2 <- 0.025
  noninfectiousuntreatedtb[1:15] <- unfixed_para$scaleinfectiousage[1] * unfixed_para$scaleinfectiousoverall * tbrate2 / 12
  noninfectiousuntreatedtb[16:65] <- unfixed_para$scaleinfectiousage[2] * unfixed_para$scaleinfectiousoverall * tbrate2 / 12
  noninfectiousuntreatedtb[66:agegroups] <- unfixed_para$scaleinfectiousage[3] * unfixed_para$scaleinfectiousoverall * tbrate2 / 12
  
  # case detection rate and treatment successful rate
  infectiousdetectionrate <- matrix(0, nrow = 101, ncol = agegroups)
  for (year in 1:101) {
    infectiousdetectionrate[year, 1:55] <- detection[year,2] * unfixed_para$scaledetectionrate[1] / 12
    infectiousdetectionrate[year, 56:65] <- detection[year,2] * 0.5 * (unfixed_para$scaledetectionrate[1] + unfixed_para$scaledetectionrate[2]) / 12
    infectiousdetectionrate[year, 66:agegroups] <- detection[year,2] * unfixed_para$scaledetectionrate[2] / 12
    if (year <= 41) {
      infectiousdetectionrate[year, ] <- infectiousdetectionrate[year, ] * 0.55 / 6.0
    } else {
      infectiousdetectionrate[year, ] <- infectiousdetectionrate[year, ] * 0.95 / 6.0
    }
  }
  
  # extra-pulmontary tuberculosis detection rate, year to month
  noninfectiousdetectionrate <- matrix(0, nrow = 101, ncol = agegroups)
  for (year in 1:101) {
    noninfectiousdetectionrate[year, ] <- unfixed_para$scalenoninfectiousdetectionrate * infectiousdetectionrate[year, ]
  }
  
  # initializing model----
  error <- NA
  
  ## compartments ----

  S <- matrix(0,agegroups) 
  Lf <- matrix(0,agegroups)
  Ls <- matrix(0,agegroups)
  C <- matrix(0,agegroups)
  Ieptb <- matrix(0,agegroups)
  Isnsc <- matrix(0,agegroups)
  Ispsc <- matrix(0,agegroups)
  Isnc <- matrix(0,agegroups)
  Ispc <- matrix(0,agegroups)
  R <- matrix(0,agegroups)

  
  ## transitions between compartments ----
  c_from_state <- c("S", "Lf", "Ls", "C", "Ieptb", "Isnsc", "Ispsc", "Isnc", "Ispc", 
                    "R", "Sv", "Cv", "Rv", "Lfp1", "Lfp2", "Lsp", "Lfv1", "Lfv2", "Lsv")
  c_to_state <- c("S", "Lf", "Ls", "C", "Ieptb", "Isnsc", "Ispsc", "Isnc", "Ispc", 
                  "R", "Sv", "Cv", "Rv", "Lfp1", "Lfp2", "Lsp", "Lfv1", "Lfv2", "Lsv",
                  "Dn","Dtb")
  transition <- array(0,
                      dim=c(19,21,agegroups),
                      dimnames = list(c_from_state,
                                      c_to_state,
                                      1:agegroups))
  
  # population initial----
  total_population <- 0
  for (age in 1:agegroups) {
    if (age<=15) {
      S[age] <- population[age,2]*unfixed_para$scaleinitialpopulation[1]
    } 
    if (age>16&age<=65) {
      S[age] <- population[age,2]*unfixed_para$scaleinitialpopulation[2]
    } 
    if (age>=66) {
      S[age] <- population[age,2]*unfixed_para$scaleinitialpopulation[3]
    } 
    total_population <- total_population+S[age]
  }
  
  # latent initial ----
  Lf <- S*0.7*0.2
  Ls <- S*0.7*0.3
  S <- S-S*0.7
  
  
  # cases initial ----
  for (i in 1:100) {
    number <- total_population*unfixed_para$scaleseed/100
    age <- sample(1:agegroups,1)
    while (S[age]<number) {
      age <- sample(1:agegroups,1)
    }
    S[age] <- S[age]-number
    Isnsc[age] <- Isnsc[age]+0.385*number
    Isnc[age] <- Isnc[age]+0.385*number
    Ispsc[age] <- Ispsc[age]+0.115*number
    Ispc[age] <- Ispc[age]+0.115*number
  }
  
  
  # loop from 1950 to 2050 ----
  simu_incidence <- tibble(year=NA,
                               incidence_rate = NA) %>%
    filter(!is.na(year))
  simu_mortality <- tibble(year=NA,
                               mortality_rate = NA) %>%
    filter(!is.na(year))
  year_subclinical_proportion <- data_frame(year = NA_integer_,
                                            type = NA,
                                            age = NA,
                                            proportion = NA) %>%
    filter(!is.na(year))


  contact_mat <- as.matrix(contact)  
  C_full <- matrix(0, nrow = 101, ncol = 101)
  for (i in 1:101) {
    for (j in 1:101) {
      if (i <= 84) {
        if (j <= 84) C_full[i, j] <- contact_mat[i, j]
        else C_full[i, j] <- contact_mat[i, 85]
      } else {
        if (j <= 84) C_full[i, j] <- contact_mat[85, j]
        else C_full[i, j] <- contact_mat[85, 85]
      }
    }
  }
  denom_factor <- ifelse(1:101 <= 84, 1, 17)  # Denominator factors
  
  
  for (year in 1:101) {
    ## aging ----
    for (age in agegroups:1) {
      if (age == agegroups) {
        S[age] <- S[age]+S[age-1]
        Lf[age] <- Lf[age]   + Lf[age-1]
        Ls[age]   <- Ls[age]   + Ls[age-1]
        C[age]    <- C[age]    + C[age-1]
        Ieptb[age] <- Ieptb[age] + Ieptb[age-1]
        Isnsc[age] <- Isnsc[age] + Isnsc[age-1]
        Ispsc[age] <- Ispsc[age] + Ispsc[age-1]
        Isnc[age]  <- Isnc[age]  + Isnc[age-1]
        Ispc[age]  <- Ispc[age]  + Ispc[age-1]
        R[age]     <- R[age]     + R[age-1]
      }
      if (age < agegroups & age>1) {
        S[age] <- S[age-1]
        Lf[age] <- Lf[age-1]
        Ls[age]   <- Ls[age-1]
        C[age]    <- C[age-1]
        Ieptb[age] <- Ieptb[age-1]
        Isnsc[age] <- Isnsc[age-1]
        Ispsc[age] <- Ispsc[age-1]
        Isnc[age]  <- Isnc[age-1]
        Ispc[age]  <- Ispc[age-1]
        R[age]     <- R[age-1]
      }
      if (age ==1) {
        S[age] <- 0
        Lf[age] <- 0
        Ls[age]   <- 0
        C[age]    <- 0
        Ieptb[age] <- 0
        Isnsc[age] <- 0
        Ispsc[age] <- 0
        Isnc[age]  <- 0
        Ispc[age]  <- 0
        R[age]     <- 0
        
      }
    }
    
    ## newborns ----
    S[1] <- total_population*birthrate[year,2]
    
    ## loop ----
    incidencerateyear <- 0
    mortalityrateyear <- 0
    for (month in 1:12) {
      for (age in 1:agegroups) {
        foi <- 0
        
        frac_vector <- 1*Ispsc + Ispc + 0.35 * (1*Isnsc + Isnc) 
        term_vec <- frac_vector / (denom_factor * population[,"group"])
        foi<- unfixed_para$scaledailycontact * 0.1 * 30 * (C_full[age,] %*% term_vec)
 
        
        ### susceptible, S to Lf, S to Dn ----
        total_prob_S <- foi + allcausemortalityrate[year,age]
        total_transition_S <- total_prob_S*S[age]
        if (total_transition_S > S[age]) {
          total_transition_S <- S[age]
        }
        if (total_transition_S == 0) {
          transition["S","Lf",age] <- 0
          transition["S","Dn",age] <- 0
        } else {
          transition["S","Lf",age] <- total_transition_S * foi / total_prob_S
          transition["S","Dn",age] <- total_transition_S - transition["S","Lf",age] 
        }  
        if (transition["S","Lf",age] < 0 ) {
          error_print <- (paste0("Error in S|it= ",",year=",year,",month=",month,",age=",age,",index=","Lf",",value=",transition["S","Lf",age]))
          error <- c(error,error_print)
        }
        if (transition["S","Dn",age] < 0 ) {
          error_print <- (paste0("Error in S|it= ",",year=",year,",month=",month,",age=",age,",index=","Dn",",value=",transition["S","Dn",age]))
          error <- c(error,error_print)
        }
        ### fast latent，Lf to Ls, Lf to C, Lf to Ieptb, Lf to Isnsc, Lf to Dn ----
        total_prob_Lf <- stabilisation[age] + fastclearance + fastreactivation[age] + allcausemortalityrate[year, age]
        total_transition_Lf <- total_prob_Lf * Lf[age]
        
        if (total_transition_Lf > Lf[age]) {
          total_transition_Lf <- Lf[age]
        }
        
        if (total_transition_Lf == 0) {
          transition["Lf", "Ls", age] <- 0         
          transition["Lf", "C", age] <- 0         
          transition["Lf", "Ieptb", age] <- 0     
          transition["Lf", "Isnsc", age] <- 0    
          transition["Lf", "Dn", age] <- 0         
        } else {
          transition["Lf", "Ls", age] <- total_transition_Lf * stabilisation[age] / total_prob_Lf
          transition["Lf", "C", age] <- total_transition_Lf * fastclearance / total_prob_Lf
          transition["Lf", "Ieptb", age] <- total_transition_Lf * fastreactivation[age] * (1 - infectiousactivecase[age]) / total_prob_Lf
          transition["Lf", "Isnsc", age] <- total_transition_Lf * fastreactivation[age] * infectiousactivecase[age]  / total_prob_Lf
          transition["Lf", "Dn", age] <- total_transition_Lf - (
            transition["Lf", "Ls", age] +
              transition["Lf", "C", age] +
              transition["Lf", "Ieptb", age] +
              transition["Lf", "Isnsc", age] 
          )
        }
        
        
        
        # slow latent，Ls to Lf, Ls to C, Ls to Ieptb, Ls to Isnsc, Ls to Dn ----
        total_prob_Ls <- (1 - protectreinfection[age]) * foi + slowclearance + slowreactivation[age] + allcausemortalityrate[year, age]
        total_transition_Ls <- total_prob_Ls * Ls[age]
        
        if (total_transition_Ls > Ls[age]) {
          total_transition_Ls <- Ls[age]
        }
        
        if (total_transition_Ls == 0) {
          transition["Ls", "Lf", age] <- 0        
          transition["Ls", "C", age] <- 0          
          transition["Ls", "Ieptb", age] <- 0     
          transition["Ls", "Isnsc", age] <- 0      
          transition["Ls", "Dn", age] <- 0         
        } else {
          transition["Ls", "Lf", age] <- total_transition_Ls * (1 - protectreinfection[age]) * foi / total_prob_Ls
          transition["Ls", "C", age] <- total_transition_Ls * slowclearance / total_prob_Ls
          transition["Ls", "Ieptb", age] <- total_transition_Ls * slowreactivation[age] * (1 - infectiousactivecase[age]) / total_prob_Ls
          transition["Ls", "Isnsc", age] <- total_transition_Ls * slowreactivation[age] * infectiousactivecase[age] / total_prob_Ls
          transition["Ls", "Dn", age] <- total_transition_Ls - (
            transition["Ls", "Lf", age] +
              transition["Ls", "C", age] +
              transition["Ls", "Ieptb", age] +
              transition["Ls", "Isnsc", age] 
          )
        }
        
        # self clearance，C to Lf, C to Dn ----
        total_prob_C <- (1 - unfixed_para$scaleprotection * protectreinfection[age]) * foi + allcausemortalityrate[year, age]
        total_transition_C <- total_prob_C * C[age]
        
        if (total_transition_C > C[age]) {
          total_transition_C <- C[age]
        }
        
        if (total_transition_C == 0) {
          transition["C", "Lf", age] <- 0  # 0
          transition["C", "Dn", age] <- 0  # 1
        } else {
          transition["C", "Lf", age] <- total_transition_C * (1 - unfixed_para$scaleprotection * protectreinfection[age]) * foi / total_prob_C
          transition["C", "Dn", age] <- total_transition_C - transition["C", "Lf", age]
        }
         ## recovered,R to Ieptb, R to Isnsc, R to Lf, R to Dn ----
        total_prob_R <- relapse[age] + (1 - protectreinfection[age]) * foi + allcausemortalityrate[year, age]
        total_transition_R <- total_prob_R * R[age]
        
        if (total_transition_R > R[age]) {
          total_transition_R <- R[age]
        }
        
        if (total_transition_R == 0) {
          transition["R", "Ieptb", age] <- 0          
          transition["R", "Isnsc", age] <- 0          
          transition["R", "Lf", age] <- 0             
          transition["R", "Dn", age] <- 0             
        } else {
          transition["R", "Ieptb", age] <- total_transition_R * relapse[age] * (1 - infectiousactivecase[age]) / total_prob_R
          transition["R", "Isnsc", age] <- total_transition_R * relapse[age] * infectiousactivecase[age] / total_prob_R
          transition["R", "Lf", age] <- total_transition_R * (1 - protectreinfection[age]) * foi / total_prob_R
          transition["R", "Dn", age] <- total_transition_R - (
            transition["R", "Ieptb", age] +
              transition["R", "Isnsc", age] +
              transition["R", "Lf", age]
          )
        }
        # extra-pulmonary TB，Ieptb to R, Ieptb to Dtb, Ieptb to Dn ----  
        total_prob_Ieptb_other <- gamma[age] + noninfectiousuntreatedtb[age] + allcausemortalityrate[year, age] 
        total_transition_Ieptb_other <- total_prob_Ieptb_other * Ieptb[age]
        
        if (total_transition_Ieptb_other > Ieptb[age]) {
          total_transition_Ieptb_other <- Ieptb[age]
        }
        if (total_transition_Ieptb_other == 0) {
          transition["Ieptb", "R", age] <- 0     # 0
          transition["Ieptb", "Dtb", age] <- 0   # 1
          transition["Ieptb", "Dn", age] <- 0    # 2
        } else {
          transition["Ieptb", "R", age] <- total_transition_Ieptb_other * (gamma[age] ) / total_prob_Ieptb_other
          transition["Ieptb", "Dtb", age] <- total_transition_Ieptb_other * noninfectiousuntreatedtb[age] / total_prob_Ieptb_other
          transition["Ieptb", "Dn", age] <- total_transition_Ieptb_other - (transition["Ieptb", "R", age] + transition["Ieptb", "Dtb", age])
        }
        
        transition_new_Ieptb <- transition["Lf", "Ieptb", age] + transition["Ls", "Ieptb", age] + transition["R", "Ieptb", age]
        transition["Ieptb", "R", age] <-transition["Ieptb", "R", age] + transition_new_Ieptb*noninfectiousdetectionrate[year, age]/ 2
    

        ### 1. smear-negative subclinical (Isnsc) ----
        total_prob_Isnsc <- 
          unfixed_para$smearclinicaltransition[1] +    
          unfixed_para$smearclinicaltransition[2] +
          (gamma[age] ) + 
          noninfectiousuntreatedtb[age] +
          allcausemortalityrate[year, age]
        
        total_transition_Isnsc <- total_prob_Isnsc * Isnsc[age]
        
        if (total_transition_Isnsc > Isnsc[age]) {
          total_transition_Isnsc <- Isnsc[age]
        }
        
        if (total_transition_Isnsc == 0) {
          transition["Isnsc", "Isnc", age] <- 0        # 0
          transition["Isnsc", "Ispsc", age] <- 0       # 1
          transition["Isnsc", "R", age] <- 0           # 2
          transition["Isnsc", "Dtb", age] <- 0         # 3
          transition["Isnsc", "Dn", age] <- 0          # 4
        } else {
          transition["Isnsc", "Isnc", age] <- total_transition_Isnsc * unfixed_para$smearclinicaltransition[1] / total_prob_Isnsc
          transition["Isnsc", "Ispsc", age] <- total_transition_Isnsc * unfixed_para$smearclinicaltransition[2] / total_prob_Isnsc
          transition["Isnsc", "R", age] <- total_transition_Isnsc * (gamma[age] ) / total_prob_Isnsc
          transition["Isnsc", "Dtb", age] <- total_transition_Isnsc * noninfectiousuntreatedtb[age] / total_prob_Isnsc
          transition["Isnsc", "Dn", age] <- total_transition_Isnsc - (
            transition["Isnsc", "Isnc", age] +
              transition["Isnsc", "Ispsc", age] +
              transition["Isnsc", "R", age] +
              transition["Isnsc", "Dtb", age]
          )
        }
        
        
        ### 2. smear-negative clinical (Isnc) ----
        total_prob_Isnc <- 
          unfixed_para$smearclinicaltransition[3] +    
          unfixed_para$smearclinicaltransition[4]*unfixed_para$smearclinicaltransition[2] +    
          noninfectiousuntreatedtb[age] +
          allcausemortalityrate[year, age]
        
        total_transition_Isnc <- total_prob_Isnc * Isnc[age]
        
        if (total_transition_Isnc > Isnc[age]) {
          total_transition_Isnc <- Isnc[age]
        }
        
        if (total_transition_Isnc == 0) {
          transition["Isnc", "Isnsc", age] <- 0        # 0
          transition["Isnc", "Ispc", age] <- 0         # 1
          transition["Isnc", "R", age] <- 0            # 2
          transition["Isnc", "Dtb", age] <- 0          # 3
          transition["Isnc", "Dn", age] <- 0           # 4
        } else {
          transition["Isnc", "Isnsc", age] <- total_transition_Isnc * unfixed_para$smearclinicaltransition[3] / total_prob_Isnc
          transition["Isnc", "Ispc", age] <- total_transition_Isnc * unfixed_para$smearclinicaltransition[4]*unfixed_para$smearclinicaltransition[2] / total_prob_Isnc
          transition["Isnc", "R", age] <- total_transition_Isnc * (0) / total_prob_Isnc
          transition["Isnc", "Dtb", age] <- total_transition_Isnc * noninfectiousuntreatedtb[age] / total_prob_Isnc
          transition["Isnc", "Dn", age] <- total_transition_Isnc - (
            transition["Isnc", "Isnsc", age] +
              transition["Isnc", "Ispc", age] +
              transition["Isnc", "R", age] +
              transition["Isnc", "Dtb", age]
          )
        }
        
        
        ### 3. smear-positive subclinical (Ispsc)  ----
        total_prob_Ispsc <- 
          unfixed_para$smearclinicaltransition[5] +    
          unfixed_para$smearclinicaltransition[6]*unfixed_para$smearclinicaltransition[1] +    
          infectiousuntreatedtb[age] +
          allcausemortalityrate[year, age]
        
        total_transition_Ispsc <- total_prob_Ispsc * Ispsc[age]
        
        if (total_transition_Ispsc > Ispsc[age]) {
          total_transition_Ispsc <- Ispsc[age]
        }
        
        if (total_transition_Ispsc == 0) {
          transition["Ispsc", "Isnsc", age] <- 0       # 0
          transition["Ispsc", "Ispc", age] <- 0        # 1
          transition["Ispsc", "R", age] <- 0           # 2
          transition["Ispsc", "Dtb", age] <- 0         # 3
          transition["Ispsc", "Dn", age] <- 0          # 4
        } else {
          transition["Ispsc", "Isnsc", age] <- total_transition_Ispsc * unfixed_para$smearclinicaltransition[5] / total_prob_Ispsc
          transition["Ispsc", "Ispc", age] <- total_transition_Ispsc * unfixed_para$smearclinicaltransition[6]*unfixed_para$smearclinicaltransition[1] / total_prob_Ispsc
          transition["Ispsc", "R", age] <- total_transition_Ispsc * (0) / total_prob_Ispsc
          transition["Ispsc", "Dtb", age] <- total_transition_Ispsc * infectiousuntreatedtb[age] / total_prob_Ispsc
          transition["Ispsc", "Dn", age] <- total_transition_Ispsc - (
            transition["Ispsc", "Isnsc", age] +
              transition["Ispsc", "Ispc", age] +
              transition["Ispsc", "R", age] +
              transition["Ispsc", "Dtb", age]
          )
        }
        
        
        ### 4. smear-positive clinical (Ispc) ----
        total_prob_Ispc <- 
          unfixed_para$smearclinicaltransition[7]*unfixed_para$smearclinicaltransition[5] +    # 
          unfixed_para$smearclinicaltransition[8]*unfixed_para$smearclinicaltransition[3] +    # 
          infectiousuntreatedtb[age] +
          allcausemortalityrate[year, age]
        
        total_transition_Ispc <- total_prob_Ispc * Ispc[age]
        
        if (total_transition_Ispc > Ispc[age]) {
          total_transition_Ispc <- Ispc[age]
        }
        
        if (total_transition_Ispc == 0) {
          transition["Ispc", "Isnc", age] <- 0         # 0
          transition["Ispc", "Ispsc", age] <- 0        # 1
          transition["Ispc", "R", age] <- 0            # 2
          transition["Ispc", "Dtb", age] <- 0          # 3
          transition["Ispc", "Dn", age] <- 0           # 4
        } else {
          transition["Ispc", "Isnc", age] <- total_transition_Ispc * unfixed_para$smearclinicaltransition[7]*unfixed_para$smearclinicaltransition[5] / total_prob_Ispc
          transition["Ispc", "Ispsc", age] <- total_transition_Ispc * unfixed_para$smearclinicaltransition[8]*unfixed_para$smearclinicaltransition[3] / total_prob_Ispc
          transition["Ispc", "R", age] <- total_transition_Ispc * (0) / total_prob_Ispc
          transition["Ispc", "Dtb", age] <- total_transition_Ispc * infectiousuntreatedtb[age] / total_prob_Ispc
          transition["Ispc", "Dn", age] <- total_transition_Ispc - (
            transition["Ispc", "Isnc", age] +
              transition["Ispc", "Ispsc", age] +
              transition["Ispc", "R", age] +
              transition["Ispc", "Dtb", age]
          )
        }

        transition_new_Isnsc <- transition["Lf", "Isnsc", age] + transition["Ls", "Isnsc", age] + transition["R", "Isnsc", age] + transition["Isnc","Isnsc",age] + transition["Ispsc","Isnsc",age]
        transition["Isnsc","R",age] <- transition["Isnsc", "R", age] + transition_new_Isnsc*noninfectiousdetectionrate[year, age]

        transition_new_Isnc <- transition["Isnsc", "Isnc", age] + transition["Ispc", "Isnc", age] 
        transition["Isnc","R",age] <- transition["Isnc", "R", age] + transition_new_Isnc*infectiousdetectionrate[year, age]
        
        transition_new_Ispsc <- transition["Isnsc", "Ispsc", age] + transition["Ispc", "Ispsc", age] 
        transition["Ispsc","R",age] <- transition["Ispsc", "R", age] + transition_new_Ispsc*noninfectiousdetectionrate[year, age]
        
        transition_new_Ispc <- + transition["Ispsc", "Ispc", age] + transition["Isnc", "Ispc", age]  
        transition["Ispc","R",age] <- transition["Ispc", "R", age] + transition_new_Ispc*infectiousdetectionrate[year, age]
      
        
        if (any(transition[,,age] < 0)) {
          neg_indices <- which(transition[,,age] < 0, arr.ind = TRUE)
          for (idx in 1:nrow(neg_indices)) {
            i <- neg_indices[idx, 1]
            j <- neg_indices[idx, 2]
            error_msg <- paste0("Error in ", i, "|it=",it,",year=", year, 
                                ",month=", month, ",age=", age, 
                                ",index=", j, ",value=", transition[i,j,age],"\n")
            error <- c(error, error_msg)
          }
        }

        
        # calculate incidence and mortality ----
        # （incidencerateyear）
        incidencerateyear <- incidencerateyear + (
          transition["Lf", "Ieptb", age] +   
            transition["Lf", "Isnsc", age] +   
            transition["Ls", "Ieptb", age] +    
            transition["Ls", "Isnsc", age] +    
            transition["R", "Ieptb", age] +    
            transition["R", "Isnsc", age]      
        )


        # （mortalityrateyear）
        mortalityrateyear <- mortalityrateyear + (
          transition["Ieptb", "Dtb", age] +  
            transition["Isnsc", "Dtb", age] +  
            transition["Isnc", "Dtb", age] +   
            transition["Ispsc", "Dtb", age] +   
            transition["Ispc", "Dtb", age]     
        )
      }
      
      # update compartments ----  //
      for (age in 1:agegroups) {
        S[age] <- S[age]-sum(transition["S",,age])+sum(transition[,"S",age])
        Lf[age] <- Lf[age] - sum(transition["Lf", , age]) + sum(transition[ , "Lf", age])
        Ls[age] <- Ls[age] - sum(transition["Ls", , age]) + sum(transition[ , "Ls", age])
        C[age] <- C[age] - sum(transition["C", , age]) + sum(transition[ , "C", age])
        Ieptb[age] <- Ieptb[age] - sum(transition["Ieptb", , age]) + sum(transition[ , "Ieptb", age])
        Isnsc[age] <- Isnsc[age] - sum(transition["Isnsc", , age]) + sum(transition[ , "Isnsc", age])
        Isnc[age] <- Isnc[age] - sum(transition["Isnc", , age]) + sum(transition[ , "Isnc", age])
        Ispsc[age] <- Ispsc[age] - sum(transition["Ispsc", , age]) + sum(transition[ , "Ispsc", age])
        Ispc[age] <- Ispc[age] - sum(transition["Ispc", , age]) + sum(transition[ , "Ispc", age])
        R[age] <- R[age] - sum(transition["R", , age]) + sum(transition[ , "R", age])
      }  
      
      
      
    }
    
    total_population_g1 <- 0
    total_population_g2 <- 0
    total_population_g3 <- 0
    for (age in 1:agegroups) {
      if (age>=1&age<=15) {
        total_population_g1 <- total_population_g1+S[age]+C[age]+Lf[age]+Ls[age]+Ieptb[age]+Isnsc[age]+Isnc[age]+Ispc[age]+Ispsc[age]+R[age]
      } else if (age >=16 & age <=65) {
        total_population_g2 <- total_population_g2+S[age]+C[age]+Lf[age]+Ls[age]+Ieptb[age]+Isnsc[age]+Isnc[age]+Ispc[age]+Ispsc[age]+R[age]
      } else  total_population_g3 <- total_population_g3+S[age]+C[age]+Lf[age]+Ls[age]+Ieptb[age]+Isnsc[age]+Isnc[age]+Ispc[age]+Ispsc[age]+R[age]
    }
    total_population <- total_population_g1+total_population_g2+total_population_g3
    
    if (total_population < 0) {
      error <- c(error,paste0("total_population < 0, year = ",year))
    }
    if (year >=1) { 
      simu_incidence <- rbind(simu_incidence,data_frame(year=year,
                                                        incidence_rate = 1e5*incidencerateyear/total_population,
                                                        incidence_number = incidencerateyear))
      simu_mortality <- rbind(simu_mortality,data_frame(year=year,
                                                        mortality_rate = 1e5*mortalityrateyear/total_population,
                                                        mortality_number = mortalityrateyear))
    }
    if (year >= 1) {
      year_subclinical_proportion <- rbind(year_subclinical_proportion,
                                      data_frame(year = year, type = "ptb", age = "15+",
                                                 proportion = sum(Isnsc[16:agegroups]+Ispsc[16:agegroups])/sum(Isnsc[16:agegroups]+Ispsc[16:agegroups]+Isnc[16:agegroups]+Ispc[16:agegroups])))
      year_subclinical_proportion <- rbind(year_subclinical_proportion,
                                      data_frame(year = year, type = "ptb-sp", age = "15+",
                                                 proportion = sum(Ispsc[16:agegroups])/sum(Ispsc[16:agegroups]+Ispc[16:agegroups])))
      year_subclinical_proportion <- rbind(year_subclinical_proportion,
                                      data_frame(year = year, type = "ptb", age = "15-59",
                                                 proportion = sum(Isnsc[16:60]+Ispsc[16:60])/sum(Isnsc[16:60]+Ispsc[16:60]+Isnc[16:60]+Ispc[16:60])))
      year_subclinical_proportion <- rbind(year_subclinical_proportion,
                                      data_frame(year = year, type = "ptb", age = "60+",
                                                 proportion = sum(Isnsc[61:agegroups]+Ispsc[61:agegroups])/sum(Isnsc[61:agegroups]+Ispsc[61:agegroups]+Isnc[61:agegroups]+Ispc[61:agegroups])))
    }

  }
  
  
  # Kept outputs for npi_sim / plot_allResult_adopted: incidence, mortality, yearly subclinical
  simu_result <- list(
            simu_incidence,
            simu_mortality,
            year_subclinical_proportion)
  return(simu_result)
}


# function ----

model_intervention <- function(unfixed_para, acf_para, tpt_para, vac_para_v_i, vac_para_v_d, mss_selec, it) {
  n_model_years <- 151L
  agegroups <- 101L
  pad_year_rows <- function(x, n_out) {
    n_in <- nrow(x)
    if (n_out <= n_in) {
      return(x[seq_len(n_out), , drop = FALSE])
    }
    rbind(x, x[rep(n_in, n_out - n_in), , drop = FALSE])
  }

  birthrate_use <- pad_year_rows(birthrate, n_model_years)
  mortalityrate_use <- pad_year_rows(mortalityrate, n_model_years)
  detection_use <- pad_year_rows(detection, n_model_years)

  pad_acf_detection <- function(acf_det, n_out) {
    d <- dim(acf_det)
    if (d[1] == n_out) {
      return(acf_det)
    }
    if (d[1] > n_out) {
      return(acf_det[seq_len(n_out), , , drop = FALSE])
    }
    out <- array(0, dim = c(n_out, d[2], d[3]))
    out[seq_len(d[1]), , ] <- acf_det
    last_year <- acf_det[d[1], , ]
    for (yy in seq.int(d[1] + 1L, n_out)) {
      out[yy, , ] <- last_year
    }
    out
  }

  d_acf <- dim(acf_para$acf_detection)
  if (length(d_acf) == 2L) {
    stopifnot(d_acf[1] %in% c(101L, n_model_years) && d_acf[2] == 4L)
    acf_para$acf_detection <- replicate(agegroups, acf_para$acf_detection, simplify = "array")
  } else {
    stopifnot(
      length(d_acf) == 3L &&
        d_acf[1] %in% c(101L, n_model_years) &&
        d_acf[2] == 4L &&
        d_acf[3] == agegroups
    )
  }
  acf_para$acf_detection <- pad_acf_detection(acf_para$acf_detection, n_model_years)

  vac_para <- c(vac_para_v_i, vac_para_v_d)

  # parameters ----
  ## fixed parameters ----
  fastclearance <- 0.0000014 / 12.0
  slowclearance <- 0.033 / 12.0
  fastreactivation_base <- 0.0087 / 12.0
  slowreactivation_base <- 0.002 / 12.0
  
  # varied parameters 
  stabilisation <- rep(0,agegroups)
  stabilisation[1:15] <- unfixed_para$stabilisation[1]/12
  stabilisation[16:65] <- unfixed_para$stabilisation[2]/12
  stabilisation[66:agegroups] <- unfixed_para$stabilisation[3]/12
  
  fastreactivation <- rep(0, agegroups)
  fastreactivation[1:15] <- unfixed_para$scalefastreactivation[1] * fastreactivation_base  # 0-14
  fastreactivation[16:65] <- unfixed_para$scalefastreactivation[2] * fastreactivation_base  # 15-64
  fastreactivation[66:agegroups] <- unfixed_para$scalefastreactivation[3] * fastreactivation_base  # 65+
  
  slowreactivation <- rep(0, agegroups)
  slowreactivation[1:15] <- unfixed_para$scaleslowreactivation[1] * slowreactivation_base  # 0-14
  slowreactivation[16:65] <- unfixed_para$scaleslowreactivation[2] * slowreactivation_base  # 15-64
  slowreactivation[66:agegroups] <- unfixed_para$scaleslowreactivation[3] * slowreactivation_base  # 65+
  
  gamma <- rep(0,agegroups)
  gamma[1:55] <- unfixed_para$gamma[1]/12
  gamma[56:65] <- (unfixed_para$gamma[1]+unfixed_para$gamma[2])*0.5/12
  gamma[66:agegroups] <- unfixed_para$gamma[2]/12
  
  relapse <- rep(0, agegroups)
  relapse[1:15] <- unfixed_para$relapse[1] / 12  # 0-14
  relapse[16:65] <- unfixed_para$relapse[2] / 12  # 15-64
  relapse[66:agegroups] <- unfixed_para$relapse[3] / 12  # 65+
  
  
  allcausemortalityrate <- matrix(0, nrow = n_model_years, ncol = agegroups)
  for (year in seq_len(n_model_years)) {
    age_group_idx <- floor((0:(agegroups-1)) / 5) + 1
    for (j in 1:15) {
      allcausemortalityrate[year, j] <- unfixed_para$scaleallcausemortality[1] * mortalityrate_use[year, age_group_idx[j]+1] / 12
    }
    for (j in 16:65) {
      allcausemortalityrate[year, j] <- unfixed_para$scaleallcausemortality[2] * mortalityrate_use[year, age_group_idx[j]+1] / 12
    }
    for (j in 66:agegroups) {
      allcausemortalityrate[year, j] <- unfixed_para$scaleallcausemortality[3] * mortalityrate_use[year, age_group_idx[j]+1] / 12
    }
    
  }
  
  
  infectiousactivecase <- rep(0, agegroups)
  infectiousactivecase[1:15] <- unfixed_para$infectiousactivecase[1]  # 0-14
  infectiousactivecase[16:65] <- unfixed_para$infectiousactivecase[2]  # 15-64
  infectiousactivecase[66:agegroups] <- unfixed_para$infectiousactivecase[3]  # 65+
  
  protectreinfection <- rep(0, agegroups)
  protectreinfection[1:65] <- unfixed_para$protectionreinfection[1]  # 0-64
  protectreinfection[66:agegroups] <- unfixed_para$protectionreinfection[2]  # 65+
  
  # smear-positive pulmonary tuberculosis mortality rate, year to month
  infectiousuntreatedtb <- rep(0, agegroups)
  tbrate1 <- 0.389
  infectiousuntreatedtb[1:15] <- unfixed_para$scaleinfectiousage[1] * unfixed_para$scaleinfectiousoverall * tbrate1 / 12
  infectiousuntreatedtb[16:65] <- unfixed_para$scaleinfectiousage[2] * unfixed_para$scaleinfectiousoverall * tbrate1 / 12
  infectiousuntreatedtb[66:agegroups] <- unfixed_para$scaleinfectiousage[3] * unfixed_para$scaleinfectiousoverall * tbrate1 / 12
  
  # smear-negative and extra-pulmonary tuberculosis mortality rate, year to month
  noninfectiousuntreatedtb <- rep(0, agegroups)
  tbrate2 <- 0.025
  noninfectiousuntreatedtb[1:15] <- unfixed_para$scaleinfectiousage[1] * unfixed_para$scaleinfectiousoverall * tbrate2 / 12
  noninfectiousuntreatedtb[16:65] <- unfixed_para$scaleinfectiousage[2] * unfixed_para$scaleinfectiousoverall * tbrate2 / 12
  noninfectiousuntreatedtb[66:agegroups] <- unfixed_para$scaleinfectiousage[3] * unfixed_para$scaleinfectiousoverall * tbrate2 / 12
  
  # case detection rate and treatment successful rate
  infectiousdetectionrate <- matrix(0, nrow = n_model_years, ncol = agegroups)
  for (year in seq_len(n_model_years)) {
    infectiousdetectionrate[year, 1:55] <- detection_use[year,2] * unfixed_para$scaledetectionrate[1] / 12
    infectiousdetectionrate[year, 56:65] <- detection_use[year,2] * 0.5 * (unfixed_para$scaledetectionrate[1] + unfixed_para$scaledetectionrate[2]) / 12
    infectiousdetectionrate[year, 66:agegroups] <- detection_use[year,2] * unfixed_para$scaledetectionrate[2] / 12
    if (year <= 41) {
      infectiousdetectionrate[year, ] <- infectiousdetectionrate[year, ] * 0.55 / 6.0
    } else {
      infectiousdetectionrate[year, ] <- infectiousdetectionrate[year, ] * 0.95 / 6.0
    }
  }
  
  # extra-pulmontary tuberculosis detection rate, year to month
  noninfectiousdetectionrate <- matrix(0, nrow = n_model_years, ncol = agegroups)
  for (year in seq_len(n_model_years)) {
    noninfectiousdetectionrate[year, ] <- unfixed_para$scalenoninfectiousdetectionrate * infectiousdetectionrate[year, ]
  }
  
  # initializing model----
  error <- NA
  
  ## compartments ----

  S <- matrix(0,agegroups) #agegroup = 101
  Lf <- matrix(0,agegroups)
  Ls <- matrix(0,agegroups)
  C <- matrix(0,agegroups)
  Ieptb <- matrix(0,agegroups)
  Isnsc <- matrix(0,agegroups)
  Ispsc <- matrix(0,agegroups)
  Isnc <- matrix(0,agegroups)
  Ispc <- matrix(0,agegroups)
  R <- matrix(0,agegroups)
  Lfp1 <- matrix(0,agegroups)
  Lfp2 <- matrix(0,agegroups)
  Lsp <- matrix(0,agegroups)
  Lfv1 <- matrix(0,agegroups)
  Lfv2 <- matrix(0,agegroups)
  Lsv <- matrix(0,agegroups)
  Sv <- matrix(0,agegroups)
  Cv <- matrix(0,agegroups)
  Rv <- matrix(0,agegroups)
  ## transitions between compartments ----
  c_from_state <- c("S", "Lf", "Ls", "C", "Ieptb", "Isnsc", "Ispsc", "Isnc", "Ispc", 
                    "R", "Sv", "Cv", "Rv", "Lfp1", "Lfp2", "Lsp", "Lfv1", "Lfv2", "Lsv")
  c_to_state <- c("S", "Lf", "Ls", "C", "Ieptb", "Isnsc", "Ispsc", "Isnc", "Ispc", 
                  "R", "Sv", "Cv", "Rv", "Lfp1", "Lfp2", "Lsp", "Lfv1", "Lfv2", "Lsv",
                  "Dn","Dtb")
  transition <- array(0,
                      dim=c(19,21,agegroups),
                      dimnames = list(c_from_state,
                                      c_to_state,
                                      1:agegroups))
  
  # population initial----
  total_population <- 0
  for (age in 1:agegroups) {
    if (age<=15) {
      S[age] <- population[age,2]*unfixed_para$scaleinitialpopulation[1]
    } 
    if (age>16&age<=65) {
      S[age] <- population[age,2]*unfixed_para$scaleinitialpopulation[2]
    } 
    if (age>=66) {
      S[age] <- population[age,2]*unfixed_para$scaleinitialpopulation[3]
    } 
    total_population <- total_population+S[age]
  }
  
  # latent initial ----
  Lf <- S*0.7*0.2
  Ls <- S*0.7*0.3
  S <- S-S*0.7
  
  
  # cases initial ----
  for (i in 1:100) {
    number <- total_population*unfixed_para$scaleseed/100
    age <- sample(1:agegroups,1)
    while (S[age]<number) {
      age <- sample(1:agegroups,1)
    }
    S[age] <- S[age]-number
    Isnsc[age] <- Isnsc[age]+0.385*number
    Isnc[age] <- Isnc[age]+0.385*number
    Ispsc[age] <- Ispsc[age]+0.115*number
    Ispc[age] <- Ispc[age]+0.115*number
  }
  
  
  # loop from 1950 to 2100 ----
  simu_incidence <- tibble(year=NA,
                               incidence_rate = NA) %>%
    filter(!is.na(year))
  simu_mortality <- tibble(year=NA,
                               mortality_rate = NA) %>%
    filter(!is.na(year))
  year_subclinical_proportion <- data_frame(year = NA_integer_,
                                            type = NA,
                                            age = NA,
                                            proportion = NA,
                                            number = NA_real_) %>%
    filter(!is.na(year))

  ## End-of-year summed compartment populations 
  compartment_year_names <- c_from_state
  simu_compartment_n <- matrix(0,
                               nrow = n_model_years,
                               ncol = length(compartment_year_names),
                               dimnames = list(NULL, compartment_year_names))

  incidence_pathway_from <- c("Lf", "Ls", "R", "Lfp1", "Lfp2", "Lsp", "Lfv1", "Lfv2", "Lsv", "Rv")
  incidence_pathway_to <- c("Ieptb", "Isnsc")
  incidence_pathway_keys <- as.vector(outer(incidence_pathway_from, incidence_pathway_to,
                                            function(a, b) paste0(a, "_to_", b)))
  simu_incidence_distribution <- tibble(year = NA_integer_,
                                        pathway = NA_character_,
                                        number = NA_real_,
                                        percent = NA_real_) %>%
    filter(!is.na(year))

  # TB death pathways 
  mortality_pathway_from <- c("Ieptb", "Isnsc", "Isnc", "Ispsc", "Ispc")
  mortality_pathway_keys <- paste0(mortality_pathway_from, "_to_Dtb")
  simu_mortality_distribution <- tibble(year = NA_integer_,
                                        pathway = NA_character_,
                                        number = NA_real_,
                                        percent = NA_real_) %>%
    filter(!is.na(year))

  contact_mat <- as.matrix(contact)  # Ensure contact is a matrix
  C_full <- matrix(0, nrow = 101, ncol = 101)
  for (i in 1:101) {
    for (j in 1:101) {
      if (i <= 84) {
        if (j <= 84) C_full[i, j] <- contact_mat[i, j]
        else C_full[i, j] <- contact_mat[i, 85]
      } else {
        if (j <= 84) C_full[i, j] <- contact_mat[85, j]
        else C_full[i, j] <- contact_mat[85, 85]
      }
    }
  }
  denom_factor <- ifelse(1:101 <= 84, 1, 17) 
 
  
  
  
  for (year in seq_len(n_model_years)) {
    print(year)
    ## aging ----
    for (age in agegroups:1) {
      if (age == agegroups) {
        S[age] <- S[age]+S[age-1]
        Lf[age] <- Lf[age]   + Lf[age-1]
        Ls[age]   <- Ls[age]   + Ls[age-1]
        C[age]    <- C[age]    + C[age-1]
        Ieptb[age] <- Ieptb[age] + Ieptb[age-1]
        Isnsc[age] <- Isnsc[age] + Isnsc[age-1]
        Ispsc[age] <- Ispsc[age] + Ispsc[age-1]
        Isnc[age]  <- Isnc[age]  + Isnc[age-1]
        Ispc[age]  <- Ispc[age]  + Ispc[age-1]
        R[age]     <- R[age]     + R[age-1]
        Lfp1[age] <- Lfp1[age] + Lfp1[age-1]
        Lfp2[age] <- Lfp2[age] + Lfp2[age-1]
        Lsp[age] <- Lsp[age] + Lsp[age-1]
        Lfv1[age] <- Lfv1[age] + Lfv1[age-1]
        Lfv2[age] <- Lfv2[age] + Lfv2[age-1]
        Lsv[age] <- Lsv[age] + Lsv[age-1]
        Sv[age] <- Sv[age] + Sv[age-1]
        Cv[age] <- Cv[age] + Cv[age-1]
        Rv[age] <- Rv[age] + Rv[age-1]  
      }
      if (age < agegroups & age>1) {
        S[age] <- S[age-1]
        Lf[age] <- Lf[age-1]
        Ls[age]   <- Ls[age-1]
        C[age]    <- C[age-1]
        Ieptb[age] <- Ieptb[age-1]
        Isnsc[age] <- Isnsc[age-1]
        Ispsc[age] <- Ispsc[age-1]
        Isnc[age]  <- Isnc[age-1]
        Ispc[age]  <- Ispc[age-1]
        R[age]     <- R[age-1]
        Lfp1[age] <- Lfp1[age-1]
        Lfp2[age] <- Lfp2[age-1]
        Lsp[age] <- Lsp[age-1]
        Lfv1[age] <- Lfv1[age-1]
        Lfv2[age] <- Lfv2[age-1]
        Lsv[age] <- Lsv[age-1]
        Sv[age] <- Sv[age-1]
        Cv[age] <- Cv[age-1]
        Rv[age] <- Rv[age-1]  
      }
      if (age ==1) {
        S[age] <- 0
        Lf[age] <- 0
        Ls[age]   <- 0
        C[age]    <- 0
        Ieptb[age] <- 0
        Isnsc[age] <- 0
        Ispsc[age] <- 0
        Isnc[age]  <- 0
        Ispc[age]  <- 0
        R[age]     <- 0
        Lfp1[age] <- 0
        Lfp2[age] <- 0
        Lsp[age] <- 0
        Lfv1[age] <- 0
        Lfv2[age] <- 0
        Lsv[age] <- 0
        Sv[age] <- 0
        Cv[age] <- 0
        Rv[age] <- 0  
      }
    }
    
    ## newborns ----
    S[1] <- total_population*birthrate_use[year,2]
    
    ## loop ----
    incidencerateyear <- 0
    mortalityrateyear <- 0
    incidence_pathway_year <- setNames(rep(0, length(incidence_pathway_keys)), incidence_pathway_keys)
    mortality_pathway_year <- setNames(rep(0, length(mortality_pathway_keys)), mortality_pathway_keys)
    for (month in 1:12) {
      for (age in 1:agegroups) {
        # age <- 3
        foi <- 0
        
        frac_vector <- 1*Ispsc + Ispc + 0.35 * (1*Isnsc + Isnc)
        term_vec <- frac_vector / (denom_factor * population[,"group"])
        foi <- unfixed_para$scaledailycontact * 0.1 * 30 * (C_full[age,] %*% term_vec)
        
        ### susceptible, S to Lf, S to Dn ----
        # and S to Sv --- vaccination
        total_prob_S <- foi + allcausemortalityrate[year,age] + vac_para$v_i[year,age]
        total_transition_S <- total_prob_S*S[age]
        if (total_transition_S > S[age]) {
          total_transition_S <- S[age]
        }
        if (total_transition_S == 0) {
          transition["S","Lf",age] <- 0
          transition["S","Dn",age] <- 0
          transition["S","Sv",age] <- 0
        } else {
          transition["S","Lf",age] <- total_transition_S * foi / total_prob_S
          transition["S","Dn",age] <- total_transition_S * allcausemortalityrate[year,age] / total_prob_S
          transition["S","Sv",age] <- total_transition_S - transition["S","Lf",age] - transition["S","Dn",age]
        }  

      # Sv
      ### Sv to S, Sv to Lf, Sv to Dn ----
        total_prob_Sv <- foi*(1-vac_para$theta_i) + allcausemortalityrate[year,age] + vac_para$w_i[year,age]
        total_transition_Sv <- total_prob_Sv*Sv[age]
        if (total_transition_Sv > Sv[age]) {
          total_transition_Sv <- Sv[age]
        }
        if (total_transition_Sv == 0) {
          transition["Sv","Lf",age] <- 0
          transition["Sv","Dn",age] <- 0
          transition["Sv","S",age] <- 0
        } else {
          transition["Sv","Lf",age] <- total_transition_Sv * foi*(1-vac_para$theta_i) / total_prob_Sv
          transition["Sv","Dn",age] <- total_transition_Sv * allcausemortalityrate[year,age] / total_prob_Sv
          transition["Sv","S",age] <- total_transition_Sv - transition["Sv","Lf",age] - transition["Sv","Dn",age]
        }  


        ### fast latent，Lf to Ls, Lf to C, Lf to Ieptb, Lf to Isnsc, Lf to Dn ----
        ### and Lf to Lfp1 --- tpt
        ### and Lf to Lfv1 --- vaccination
        total_prob_Lf <- stabilisation[age] + fastclearance + fastreactivation[age] + allcausemortalityrate[year, age] + tpt_para$tpt_rate[year,age] + vac_para$v_d[year,age]
        total_transition_Lf <- total_prob_Lf * Lf[age]
        
        if (total_transition_Lf > Lf[age]) {
          total_transition_Lf <- Lf[age]
        }
        
        if (total_transition_Lf == 0) {
          transition["Lf", "Ls", age] <- 0      
          transition["Lf", "C", age] <- 0          
          transition["Lf", "Ieptb", age] <- 0    
          transition["Lf", "Isnsc", age] <- 0      
          transition["Lf", "Dn", age] <- 0       
          transition["Lf", "Lfp1", age] <- 0
          transition["Lf", "Lfv1", age] <- 0
        } else {
          transition["Lf", "Ls", age] <- total_transition_Lf * stabilisation[age] / total_prob_Lf
          transition["Lf", "C", age] <- total_transition_Lf * fastclearance / total_prob_Lf
          transition["Lf", "Ieptb", age] <- total_transition_Lf * fastreactivation[age] * (1 - infectiousactivecase[age]) / total_prob_Lf
          transition["Lf", "Isnsc", age] <- total_transition_Lf * fastreactivation[age] * infectiousactivecase[age]  / total_prob_Lf
          transition["Lf", "Lfp1", age] <- total_transition_Lf * tpt_para$tpt_rate[year,age] / total_prob_Lf
          transition["Lf", "Lfv1", age] <- total_transition_Lf * vac_para$v_d[year,age] / total_prob_Lf
          transition["Lf", "Dn", age] <- total_transition_Lf - (
            transition["Lf", "Ls", age] +
              transition["Lf", "C", age] +
              transition["Lf", "Ieptb", age] +
              transition["Lf", "Isnsc", age] +
              transition["Lf", "Lfp1", age] +
              transition["Lf", "Lfv1", age]
          )
        }
        
        # Lfp1 
        # Lfp1 to Lfp2, to C, to Ieptb, to Isnsc,  to Dn 
        total_prob_Lfp1 <- stabilisation[age] + fastclearance + fastreactivation[age] * (1 - tpt_para$theta_t) + allcausemortalityrate[year, age] 
        total_transition_Lfp1 <- total_prob_Lfp1 * Lfp1[age]
        if (total_transition_Lfp1 > Lfp1[age]) {
          total_transition_Lfp1 <- Lfp1[age]
        }
        if (total_transition_Lfp1 == 0) {
          transition["Lfp1", "Lfp2", age] <- 0
          transition["Lfp1", "C", age] <- 0
          transition["Lfp1", "Ieptb", age] <- 0
          transition["Lfp1", "Isnsc", age] <- 0
          transition["Lfp1", "Dn", age] <- 0
        } else {
          transition["Lfp1", "Lfp2", age] <- total_transition_Lfp1 * stabilisation[age] / total_prob_Lfp1
          transition["Lfp1", "C", age] <- total_transition_Lfp1 * fastclearance / total_prob_Lfp1
          transition["Lfp1", "Ieptb", age] <- total_transition_Lfp1 * fastreactivation[age] * (1 - tpt_para$theta_t)*(1 - infectiousactivecase[age]) / total_prob_Lfp1
          transition["Lfp1", "Isnsc", age] <- total_transition_Lfp1 * fastreactivation[age] * (1-tpt_para$theta_t)*infectiousactivecase[age] / total_prob_Lfp1
          transition["Lfp1", "Dn", age] <- total_transition_Lfp1 - (transition["Lfp1", "Lfp2", age] + transition["Lfp1", "C", age] + transition["Lfp1", "Ieptb", age] + transition["Lfp1", "Isnsc", age])
        }


        # Lfp2
        # Lfp2 to Lf, to Ls,to C, to Ieptb, to Isnsc, to Dn 
        total_prob_Lfp2 <- (1 - protectreinfection[age]) * foi + tpt_para$w_t1 + slowclearance + slowreactivation[age] * (1 - tpt_para$theta_t) + allcausemortalityrate[year, age] 
        total_transition_Lfp2 <- total_prob_Lfp2 * Lfp2[age]
        if (total_transition_Lfp2 > Lfp2[age]) {
          total_transition_Lfp2 <- Lfp2[age]
        }
        if (total_transition_Lfp2 == 0) {
          transition["Lfp2", "Lfp1", age] <- 0
          transition["Lfp2", "Ls", age] <- 0
          transition["Lfp2", "C", age] <- 0
          transition["Lfp2", "Ieptb", age] <- 0
          transition["Lfp2", "Isnsc", age] <- 0
          transition["Lfp2", "Dn", age] <- 0
        } else {
          transition["Lfp2", "Lfp1", age] <- total_transition_Lfp2 * (1 - protectreinfection[age]) * foi / total_prob_Lfp2
          transition["Lfp2", "Ls", age] <- total_transition_Lfp2 * tpt_para$w_t1 / total_prob_Lfp2
          transition["Lfp2", "C", age] <- total_transition_Lfp2 * slowclearance / total_prob_Lfp2
          transition["Lfp2", "Ieptb", age] <- total_transition_Lfp2 * (1 - tpt_para$theta_t)* slowreactivation[age] * (1 - infectiousactivecase[age]) / total_prob_Lfp2
          transition["Lfp2", "Isnsc", age] <- total_transition_Lfp2 * (1 - tpt_para$theta_t)* slowreactivation[age] * infectiousactivecase[age] / total_prob_Lfp2
          transition["Lfp2", "Dn", age] <- total_transition_Lfp2 - (transition["Lfp2", "Lfp1", age] + transition["Lfp2", "Ls", age] + transition["Lfp2", "C", age] + transition["Lfp2", "Ieptb", age] + transition["Lfp2", "Isnsc", age])
        }


        # Lsp
        # Lsp to Lf, to Ls, to C, to Ieptb, to Isnsc, to Dn 
        total_prob_Lsp <- (1 - protectreinfection[age]) * foi + tpt_para$w_t2 + slowclearance + slowreactivation[age] * (1 - tpt_para$theta_t) + allcausemortalityrate[year, age] 
        total_transition_Lsp <- total_prob_Lsp * Lsp[age]
        if (total_transition_Lsp > Lsp[age]) {
          total_transition_Lsp <- Lsp[age]
        }
        if (total_transition_Lsp == 0) {
          transition["Lsp", "Ls", age] <- 0
          transition["Lsp", "Lf", age] <- 0
          transition["Lsp", "C", age] <- 0
          transition["Lsp", "Ieptb", age] <- 0
          transition["Lsp", "Isnsc", age] <- 0
          transition["Lsp", "Dn", age] <- 0
        } else {
          transition["Lsp", "Lf", age] <- total_transition_Lsp * (1 - protectreinfection[age]) * foi / total_prob_Lsp
          transition["Lsp", "Ls", age] <- total_transition_Lsp * tpt_para$w_t2 / total_prob_Lsp
          transition["Lsp", "C", age] <- total_transition_Lsp * slowclearance / total_prob_Lsp
          transition["Lsp", "Ieptb", age] <- total_transition_Lsp * (1 - tpt_para$theta_t)* slowreactivation[age] * (1 - infectiousactivecase[age]) / total_prob_Lsp
          transition["Lsp", "Isnsc", age] <- total_transition_Lsp * (1 - tpt_para$theta_t)* slowreactivation[age] * infectiousactivecase[age] / total_prob_Lsp
          transition["Lsp", "Dn", age] <- total_transition_Lsp - (transition["Lsp", "Ls", age] + transition["Lsp", "Lf", age] + transition["Lsp", "C", age] + transition["Lsp", "Ieptb", age] + transition["Lsp", "Isnsc", age])
        }

        # Lfv1
        # Lfv1 to Lfv2, to C, to Ieptb, to Isnsc, to Dn 
        total_prob_Lfv1 <- stabilisation[age] + fastclearance + fastreactivation[age] * (1 - vac_para$theta_d) + allcausemortalityrate[year, age] 
        total_transition_Lfv1 <- total_prob_Lfv1 * Lfv1[age]
        if (total_transition_Lfv1 > Lfv1[age]) {
          total_transition_Lfv1 <- Lfv1[age]
        }
        if (total_transition_Lfv1 == 0) {
          transition["Lfv1", "Lfv2", age] <- 0
          transition["Lfv1", "C", age] <- 0
          transition["Lfv1", "Ieptb", age] <- 0
          transition["Lfv1", "Isnsc", age] <- 0
          transition["Lfv1", "Dn", age] <- 0
        } else {
          transition["Lfv1", "Lfv2", age] <- total_transition_Lfv1 * stabilisation[age] / total_prob_Lfv1
          transition["Lfv1", "C", age] <- total_transition_Lfv1 * fastclearance / total_prob_Lfv1
          transition["Lfv1", "Ieptb", age] <- total_transition_Lfv1 * fastreactivation[age] * (1 - vac_para$theta_d)*(1 - infectiousactivecase[age]) / total_prob_Lfv1
          transition["Lfv1", "Isnsc", age] <- total_transition_Lfv1 * fastreactivation[age] * (1-vac_para$theta_d)*infectiousactivecase[age] / total_prob_Lfv1
          transition["Lfv1", "Dn", age] <- total_transition_Lfv1 - (transition["Lfv1", "Lfv2", age] + transition["Lfv1", "C", age] + transition["Lfv1", "Ieptb", age] + transition["Lfv1", "Isnsc", age])
        }


        # Lfv2
        # Lfv2 to Lf, to Ls,to C, to Ieptb, to Isnsc, to Dn 
        total_prob_Lfv2 <- (1 - protectreinfection[age]) * foi + vac_para$w_d1 + slowclearance + slowreactivation[age] * (1 - vac_para$theta_d) + allcausemortalityrate[year, age] 
        total_transition_Lfv2 <- total_prob_Lfv2 * Lfv2[age]
        if (total_transition_Lfv2 > Lfv2[age]) {
          total_transition_Lfv2 <- Lfv2[age]
        }
        if (total_transition_Lfv2 == 0) {
          transition["Lfv2", "Lf", age] <- 0
          transition["Lfv2", "Ls", age] <- 0
          transition["Lfv2", "C", age] <- 0
          transition["Lfv2", "Ieptb", age] <- 0
          transition["Lfv2", "Isnsc", age] <- 0
          transition["Lfv2", "Dn", age] <- 0
        } else {
          transition["Lfv2", "Lf", age] <- total_transition_Lfv2 * (1 - protectreinfection[age]) * foi / total_prob_Lfv2
          transition["Lfv2", "Ls", age] <- total_transition_Lfv2 * vac_para$w_d1 / total_prob_Lfv2
          transition["Lfv2", "C", age] <- total_transition_Lfv2 * slowclearance / total_prob_Lfv2
          transition["Lfv2", "Ieptb", age] <- total_transition_Lfv2 * (1 - vac_para$theta_d)* slowreactivation[age] * (1 - infectiousactivecase[age]) / total_prob_Lfv2
          transition["Lfv2", "Isnsc", age] <- total_transition_Lfv2 * (1 - vac_para$theta_d)* slowreactivation[age] * infectiousactivecase[age] / total_prob_Lfv2
          transition["Lfv2", "Dn", age] <- total_transition_Lfv2 - (transition["Lfv2", "Lf", age] + transition["Lfv2", "Ls", age] + transition["Lfv2", "C", age] + transition["Lfv2", "Ieptb", age] + transition["Lfv2", "Isnsc", age])
        }


        # Lsv
        # Lsv to Lf, to Ls, to C, to Ieptb, to Isnsc, to Dn 
        total_prob_Lsv <- (1 - protectreinfection[age]) * foi + vac_para$w_d2 + slowclearance + slowreactivation[age] * (1 - vac_para$theta_d) + allcausemortalityrate[year, age] 
        total_transition_Lsv <- total_prob_Lsv * Lsv[age]
        if (total_transition_Lsv > Lsv[age]) {
          total_transition_Lsv <- Lsv[age]
        }
        if (total_transition_Lsv == 0) {
          transition["Lsv", "Lf", age] <- 0
          transition["Lsv", "Ls", age] <- 0
          transition["Lsv", "C", age] <- 0
          transition["Lsv", "Ieptb", age] <- 0
          transition["Lsv", "Isnsc", age] <- 0
          transition["Lsv", "Dn", age] <- 0
        } else {
          transition["Lsv", "Lf", age] <- total_transition_Lsv * (1 - protectreinfection[age]) * foi / total_prob_Lsv
          transition["Lsv", "Ls", age] <- total_transition_Lsv * vac_para$w_d2 / total_prob_Lsv
          transition["Lsv", "C", age] <- total_transition_Lsv * slowclearance / total_prob_Lsv
          transition["Lsv", "Ieptb", age] <- total_transition_Lsv * (1 - vac_para$theta_d)* slowreactivation[age] * (1 - infectiousactivecase[age]) / total_prob_Lsv
          transition["Lsv", "Isnsc", age] <- total_transition_Lsv * (1 - vac_para$theta_d)* slowreactivation[age] * infectiousactivecase[age] / total_prob_Lsv
          transition["Lsv", "Dn", age] <- total_transition_Lsv - (transition["Lsv", "Lf", age] + transition["Lsv", "Ls", age] + transition["Lsv", "C", age] + transition["Lsv", "Ieptb", age] + transition["Lsv", "Isnsc", age])
        }

        # slow latent，Ls to Lf, Ls to C, Ls to Ieptb, Ls to Isnsc, Ls to Dn ----
        ### and Ls to Lsp --- tpt
        ### and Ls to Lsv --- vaccination

        total_prob_Ls <- (1 - protectreinfection[age]) * foi + slowclearance + slowreactivation[age] + allcausemortalityrate[year, age] + tpt_para$tpt_rate[year,age] + vac_para$v_d[year,age]
        total_transition_Ls <- total_prob_Ls * Ls[age]
        
        if (total_transition_Ls > Ls[age]) {
          total_transition_Ls <- Ls[age]
        }
        
        if (total_transition_Ls == 0) {
          transition["Ls", "Lf", age] <- 0        
          transition["Ls", "C", age] <- 0          
          transition["Ls", "Ieptb", age] <- 0    
          transition["Ls", "Isnsc", age] <- 0     
          transition["Ls", "Dn", age] <- 0         
          transition["Ls", "Lsp", age] <- 0
          transition["Ls", "Lsv", age] <- 0
        } else {
          transition["Ls", "Lf", age] <- total_transition_Ls * (1 - protectreinfection[age]) * foi / total_prob_Ls
          transition["Ls", "C", age] <- total_transition_Ls * slowclearance / total_prob_Ls
          transition["Ls", "Ieptb", age] <- total_transition_Ls * slowreactivation[age] * (1 - infectiousactivecase[age]) / total_prob_Ls
          transition["Ls", "Isnsc", age] <- total_transition_Ls * slowreactivation[age] * infectiousactivecase[age] / total_prob_Ls
          transition["Ls", "Lsp", age] <- total_transition_Ls * tpt_para$tpt_rate[year,age] / total_prob_Ls
          transition["Ls", "Lsv", age] <- total_transition_Ls * vac_para$v_d[year,age] / total_prob_Ls
          transition["Ls", "Dn", age] <- total_transition_Ls - (
            transition["Ls", "Lf", age] +
              transition["Ls", "C", age] +
              transition["Ls", "Ieptb", age] +
              transition["Ls", "Isnsc", age] +
              transition["Ls", "Lsp", age] +
              transition["Ls", "Lsv", age]
          )
        }
        

        
        # self clearance，C to Lf, C to Dn ----
        # and C to Cv ---vaccine, pretect from infection
        total_prob_C <- (1 - unfixed_para$scaleprotection * protectreinfection[age]) * foi + allcausemortalityrate[year, age] + vac_para$v_i[year,age]
        total_transition_C <- total_prob_C * C[age]
        
        if (total_transition_C > C[age]) {
          total_transition_C <- C[age]
        }
        
        if (total_transition_C == 0) {
          transition["C", "Lf", age] <- 0  # 0
          transition["C", "Dn", age] <- 0  # 1
          transition["C", "Cv", age] <- 0
        } else {
          transition["C", "Lf", age] <- total_transition_C * (1 - unfixed_para$scaleprotection * protectreinfection[age]) * foi / total_prob_C
          transition["C", "Dn", age] <- total_transition_C * allcausemortalityrate[year, age] / total_prob_C
          transition["C", "Cv", age] <- total_transition_C - transition["C", "Lf", age] - transition["C", "Dn", age]
        }
        
        # Cv
        # Cv to Lf, to C, to Dn
        total_prob_Cv <- (1-vac_para$theta_i)*(1 - unfixed_para$scaleprotection * protectreinfection[age]) * foi + vac_para$w_i[year,age] + allcausemortalityrate[year, age] 
        total_transition_Cv <- total_prob_Cv * Cv[age]
        
        if (total_transition_Cv > Cv[age]) {
          total_transition_Cv <- Cv[age]
        }
        
        if (total_transition_Cv  == 0) {
          transition["Cv", "Lf", age] <- 0  
          transition["Cv", "C", age] <- 0
          transition["Cv", "Dn", age] <- 0  
        } else {
          transition["Cv", "Lf", age] <- total_transition_Cv * (1 - vac_para$theta_i)*(1 - unfixed_para$scaleprotection * protectreinfection[age]) * foi / total_prob_Cv
          transition["Cv", "C", age] <- total_transition_Cv * vac_para$w_i[year,age] / total_prob_Cv
          transition["Cv", "Dn", age] <- total_transition_Cv - transition["Cv", "Lf", age] - transition["Cv", "C", age]
        }
        

        ## recovered,R to Ieptb, R to Isnsc, R to Lf, R to Dn ----
        ## and R to Rv --- vaccination
        total_prob_R <- relapse[age] + (1 - protectreinfection[age]) * foi + allcausemortalityrate[year, age] + vac_para$v_i[year,age]
        total_transition_R <- total_prob_R * R[age]
        
        if (total_transition_R > R[age]) {
          total_transition_R <- R[age]
        }
        
        if (total_transition_R == 0) {
          transition["R", "Ieptb", age] <- 0         
          transition["R", "Isnsc", age] <- 0       
          transition["R", "Lf", age] <- 0             
          transition["R", "Dn", age] <- 0            
          transition["R", "Rv", age] <- 0
        } else {
          transition["R", "Ieptb", age] <- total_transition_R * relapse[age] * (1 - infectiousactivecase[age]) / total_prob_R
          transition["R", "Isnsc", age] <- total_transition_R * relapse[age] * infectiousactivecase[age] / total_prob_R
          transition["R", "Rv", age] <- total_transition_R * vac_para$v_i[year,age] / total_prob_R
          transition["R", "Lf", age] <- total_transition_R * (1 - protectreinfection[age]) * foi / total_prob_R
          transition["R", "Dn", age] <- total_transition_R - (
            transition["R", "Ieptb", age] +
              transition["R", "Isnsc", age] +
              transition["R", "Lf", age] +
              transition["R", "Rv", age]
          )
        }


        # Rv
        # Rv to R, to Ieptb, Rv to Isnsc, Rv to Lf, Rv to Dn ----
        total_prob_Rv <- vac_para$w_i[year,age] + (1-vac_para$theta_r)*relapse[age] + (1-vac_para$theta_i)*(1 - protectreinfection[age]) * foi + allcausemortalityrate[year, age]
        total_transition_Rv <- total_prob_Rv * Rv[age]
        
        if (total_transition_Rv > Rv[age]) {
          total_transition_Rv <- Rv[age]
        }
        
        if (total_transition_Rv == 0) {
          transition["Rv", "R", age] <- 0          # 0
          transition["Rv", "Ieptb", age] <- 0          # 1
          transition["Rv", "Isnsc", age] <- 0          # 2
          transition["Rv", "Lf", age] <- 0             # 3
          transition["Rv", "Dn", age] <- 0             # 4
        } else {
          transition["Rv", "R", age] <- total_transition_Rv * vac_para$w_i[year,age] / total_prob_Rv
          transition["Rv", "Ieptb", age] <- total_transition_Rv * (1-vac_para$theta_r)*relapse[age] * (1 - infectiousactivecase[age]) / total_prob_Rv
          transition["Rv", "Isnsc", age] <- total_transition_Rv * (1-vac_para$theta_r)*relapse[age] * infectiousactivecase[age] / total_prob_Rv
          transition["Rv", "Lf", age] <- total_transition_Rv * (1-vac_para$theta_i)*(1 - protectreinfection[age]) * foi / total_prob_Rv
          transition["Rv", "Dn", age] <- total_transition_Rv - (
            transition["Rv", "R", age] +
              transition["Rv", "Ieptb", age] +
              transition["Rv", "Isnsc", age] +
              transition["Rv", "Lf", age]
          )
        }


        # extra-pulmonary TB，Ieptb to R, Ieptb to Dtb, Ieptb to Dn ----  
        total_prob_Ieptb_other <- gamma[age] + noninfectiousuntreatedtb[age] + allcausemortalityrate[year, age] 
        total_transition_Ieptb_other <- total_prob_Ieptb_other * Ieptb[age]
        
        if (total_transition_Ieptb_other > Ieptb[age]) {
          total_transition_Ieptb_other <- Ieptb[age]
        }
        if (total_transition_Ieptb_other == 0) {
          transition["Ieptb", "R", age] <- 0     # 0
          transition["Ieptb", "Dtb", age] <- 0   # 1
          transition["Ieptb", "Dn", age] <- 0    # 2
        } else {
          transition["Ieptb", "R", age] <- total_transition_Ieptb_other * (gamma[age] ) / total_prob_Ieptb_other
          transition["Ieptb", "Dtb", age] <- total_transition_Ieptb_other * noninfectiousuntreatedtb[age] / total_prob_Ieptb_other
          transition["Ieptb", "Dn", age] <- total_transition_Ieptb_other - (transition["Ieptb", "R", age] + transition["Ieptb", "Dtb", age])
        }
        
        transition_new_Ieptb <- transition["Lf", "Ieptb", age] + transition["Ls", "Ieptb", age] + transition["R", "Ieptb", age] +
                                transition["Lfp1", "Ieptb", age] + transition["Lfp2", "Ieptb", age] + transition["Lsp", "Ieptb", age] + transition["Lfv1", "Ieptb", age] + transition["Lfv2", "Ieptb", age] + transition["Lsv", "Ieptb", age] + transition["Rv", "Ieptb", age] 
        transition["Ieptb", "R", age] <-transition["Ieptb", "R", age] + transition_new_Ieptb*noninfectiousdetectionrate[year, age]/ 2
    

        ### 1. smear-negative subclinical (Isnsc) ----
        total_prob_Isnsc <- 
          unfixed_para$smearclinicaltransition[1] +    
          unfixed_para$smearclinicaltransition[2] +
          (gamma[age] ) + 
          noninfectiousuntreatedtb[age] +
          allcausemortalityrate[year, age] +
          acf_para$acf_detection[year, 1, age]*acf_para$acf_treatment[1]  
        
        total_transition_Isnsc <- total_prob_Isnsc * Isnsc[age]
        
        if (total_transition_Isnsc > Isnsc[age]) {
          total_transition_Isnsc <- Isnsc[age]
        }
        
        if (total_transition_Isnsc == 0) {
          transition["Isnsc", "Isnc", age] <- 0        # 0
          transition["Isnsc", "Ispsc", age] <- 0       # 1
          transition["Isnsc", "R", age] <- 0           # 2
          transition["Isnsc", "Dtb", age] <- 0         # 3
          transition["Isnsc", "Dn", age] <- 0          # 4
        } else {
          transition["Isnsc", "Isnc", age] <- total_transition_Isnsc * unfixed_para$smearclinicaltransition[1] / total_prob_Isnsc
          transition["Isnsc", "Ispsc", age] <- total_transition_Isnsc * unfixed_para$smearclinicaltransition[2] / total_prob_Isnsc
          transition["Isnsc", "R", age] <- total_transition_Isnsc * (gamma[age]+acf_para$acf_detection[year, 1, age]*acf_para$acf_treatment[1]) / total_prob_Isnsc
          transition["Isnsc", "Dtb", age] <- total_transition_Isnsc * noninfectiousuntreatedtb[age] / total_prob_Isnsc
          transition["Isnsc", "Dn", age] <- total_transition_Isnsc - (
            transition["Isnsc", "Isnc", age] +
              transition["Isnsc", "Ispsc", age] +
              transition["Isnsc", "R", age] +
              transition["Isnsc", "Dtb", age]
          )
        }
        
        
        ### 2. smear-negative clinical (Isnc) ----
        total_prob_Isnc <- 
          unfixed_para$smearclinicaltransition[3] +    
          unfixed_para$smearclinicaltransition[4]*unfixed_para$smearclinicaltransition[2] +    
          noninfectiousuntreatedtb[age] +
          allcausemortalityrate[year, age]+ 
          acf_para$acf_detection[year, 2, age]*acf_para$acf_treatment[2]  
        
        total_transition_Isnc <- total_prob_Isnc * Isnc[age]
        
        if (total_transition_Isnc > Isnc[age]) {
          total_transition_Isnc <- Isnc[age]
        }
        
        if (total_transition_Isnc == 0) {
          transition["Isnc", "Isnsc", age] <- 0        # 0
          transition["Isnc", "Ispc", age] <- 0         # 1
          transition["Isnc", "R", age] <- 0            # 2
          transition["Isnc", "Dtb", age] <- 0          # 3
          transition["Isnc", "Dn", age] <- 0           # 4
        } else {
          transition["Isnc", "Isnsc", age] <- total_transition_Isnc * unfixed_para$smearclinicaltransition[3] / total_prob_Isnc
          transition["Isnc", "Ispc", age] <- total_transition_Isnc * unfixed_para$smearclinicaltransition[4]*unfixed_para$smearclinicaltransition[2] / total_prob_Isnc
          transition["Isnc", "R", age] <- total_transition_Isnc * (0+acf_para$acf_detection[year, 2, age]*acf_para$acf_treatment[2]) / total_prob_Isnc
          transition["Isnc", "Dtb", age] <- total_transition_Isnc * noninfectiousuntreatedtb[age] / total_prob_Isnc
          transition["Isnc", "Dn", age] <- total_transition_Isnc - (
            transition["Isnc", "Isnsc", age] +
              transition["Isnc", "Ispc", age] +
              transition["Isnc", "R", age] +
              transition["Isnc", "Dtb", age]
          )
        }
        
        
        ### 3. smear-positive subclinical (Ispsc)  ----
        total_prob_Ispsc <- 
          unfixed_para$smearclinicaltransition[5] +    
          unfixed_para$smearclinicaltransition[6]*unfixed_para$smearclinicaltransition[1] +    
          infectiousuntreatedtb[age] +
          allcausemortalityrate[year, age]+
          acf_para$acf_detection[year, 3, age]*acf_para$acf_treatment[3]   
        
        total_transition_Ispsc <- total_prob_Ispsc * Ispsc[age]
        
        if (total_transition_Ispsc > Ispsc[age]) {
          total_transition_Ispsc <- Ispsc[age]
        }
        
        if (total_transition_Ispsc == 0) {
          transition["Ispsc", "Isnsc", age] <- 0       # 0
          transition["Ispsc", "Ispc", age] <- 0        # 1
          transition["Ispsc", "R", age] <- 0           # 2
          transition["Ispsc", "Dtb", age] <- 0         # 3
          transition["Ispsc", "Dn", age] <- 0          # 4
        } else {
          transition["Ispsc", "Isnsc", age] <- total_transition_Ispsc * unfixed_para$smearclinicaltransition[5] / total_prob_Ispsc
          transition["Ispsc", "Ispc", age] <- total_transition_Ispsc * unfixed_para$smearclinicaltransition[6]*unfixed_para$smearclinicaltransition[1] / total_prob_Ispsc
          transition["Ispsc", "R", age] <- total_transition_Ispsc * (0+acf_para$acf_detection[year, 3, age]*acf_para$acf_treatment[3]) / total_prob_Ispsc
          transition["Ispsc", "Dtb", age] <- total_transition_Ispsc * infectiousuntreatedtb[age] / total_prob_Ispsc
          transition["Ispsc", "Dn", age] <- total_transition_Ispsc - (
            transition["Ispsc", "Isnsc", age] +
              transition["Ispsc", "Ispc", age] +
              transition["Ispsc", "R", age] +
              transition["Ispsc", "Dtb", age]
          )
        }
        
        
        ### 4. smear-positive clinical (Ispc) ----
        total_prob_Ispc <- 
          unfixed_para$smearclinicaltransition[7]*unfixed_para$smearclinicaltransition[5] +    
          unfixed_para$smearclinicaltransition[8]*unfixed_para$smearclinicaltransition[3] +    
          infectiousuntreatedtb[age] +
          allcausemortalityrate[year, age]+
          acf_para$acf_detection[year, 4, age]*acf_para$acf_treatment[4]   
        
        total_transition_Ispc <- total_prob_Ispc * Ispc[age]
        
        if (total_transition_Ispc > Ispc[age]) {
          total_transition_Ispc <- Ispc[age]
        }
        
        if (total_transition_Ispc == 0) {
          transition["Ispc", "Isnc", age] <- 0         # 0
          transition["Ispc", "Ispsc", age] <- 0        # 1
          transition["Ispc", "R", age] <- 0            # 2
          transition["Ispc", "Dtb", age] <- 0          # 3
          transition["Ispc", "Dn", age] <- 0           # 4
        } else {
          transition["Ispc", "Isnc", age] <- total_transition_Ispc * unfixed_para$smearclinicaltransition[7]*unfixed_para$smearclinicaltransition[5] / total_prob_Ispc
          transition["Ispc", "Ispsc", age] <- total_transition_Ispc * unfixed_para$smearclinicaltransition[8]*unfixed_para$smearclinicaltransition[3] / total_prob_Ispc
          transition["Ispc", "R", age] <- total_transition_Ispc * (0+acf_para$acf_detection[year, 4, age]*acf_para$acf_treatment[4]) / total_prob_Ispc
          transition["Ispc", "Dtb", age] <- total_transition_Ispc * infectiousuntreatedtb[age] / total_prob_Ispc
          transition["Ispc", "Dn", age] <- total_transition_Ispc - (
            transition["Ispc", "Isnc", age] +
              transition["Ispc", "Ispsc", age] +
              transition["Ispc", "R", age] +
              transition["Ispc", "Dtb", age]
          )
        }

        transition_new_Isnsc <- transition["Lf", "Isnsc", age] + transition["Ls", "Isnsc", age] + transition["R", "Isnsc", age] + transition["Isnc","Isnsc",age] + transition["Ispsc","Isnsc",age] + 
                                transition["Lfp1", "Isnsc", age] + transition["Lfp2", "Isnsc", age] + transition["Lsp", "Isnsc", age] + transition["Lfv1", "Isnsc", age] + transition["Lfv2", "Isnsc", age] + transition["Lsv", "Isnsc", age] + transition["Rv", "Isnsc", age] 

        transition["Isnsc","R",age] <- transition["Isnsc", "R", age] + transition_new_Isnsc*noninfectiousdetectionrate[year, age]

        transition_new_Isnc <- transition["Isnsc", "Isnc", age] + transition["Ispc", "Isnc", age] 
        transition["Isnc","R",age] <- transition["Isnc", "R", age] + transition_new_Isnc*infectiousdetectionrate[year, age]
        
        transition_new_Ispsc <- transition["Isnsc", "Ispsc", age] + transition["Ispc", "Ispsc", age] 
        transition["Ispsc","R",age] <- transition["Ispsc", "R", age] + transition_new_Ispsc*noninfectiousdetectionrate[year, age]
        
        transition_new_Ispc <- + transition["Ispsc", "Ispc", age] + transition["Isnc", "Ispc", age]  
        transition["Ispc","R",age] <- transition["Ispc", "R", age] + transition_new_Ispc*infectiousdetectionrate[year, age]

        
   
        if (any(transition[,,age] < 0)) {
          neg_indices <- which(transition[,,age] < 0, arr.ind = TRUE)
          for (idx in 1:nrow(neg_indices)) {
            i <- neg_indices[idx, 1]
            j <- neg_indices[idx, 2]
            error_msg <- paste0("Error in ", i, "|it=",it,",year=", year, 
                                ",month=", month, ",age=", age, 
                                ",index=", j, ",value=", transition[i,j,age],"\n")
            error <- c(error, error_msg)
          }
        }
  
        
        for (fr in incidence_pathway_from) {
          for (to in incidence_pathway_to) {
            pk <- paste0(fr, "_to_", to)
            incidence_pathway_year[pk] <- incidence_pathway_year[pk] + transition[fr, to, age]
          }
        }

        # calculate incidence and mortality ----
        # （incidencerateyear）
        incidencerateyear <- incidencerateyear + (
          transition["Lf", "Ieptb", age] +    
            transition["Lf", "Isnsc", age] +    
            transition["Ls", "Ieptb", age] +    
            transition["Ls", "Isnsc", age] +    
            transition["R", "Ieptb", age] +     
            transition["R", "Isnsc", age] +    
            transition["Lfp1", "Ieptb", age] + 
            transition["Lfp1", "Isnsc", age] +
            transition["Lfp2", "Ieptb", age] + 
            transition["Lfp2", "Isnsc", age] +
            transition["Lsp", "Ieptb", age] + 
            transition["Lsp", "Isnsc", age] +
            transition["Lfv1", "Ieptb", age] + 
            transition["Lfv1", "Isnsc", age] +
            transition["Lfv2", "Ieptb", age] + 
            transition["Lfv2", "Isnsc", age] +
            transition["Lsv", "Ieptb", age] + 
            transition["Lsv", "Isnsc", age] +
            transition["Rv", "Ieptb", age] +
            transition["Rv", "Isnsc", age]
        )


        # （mortalityrateyear）
        mortalityrateyear <- mortalityrateyear + (
          transition["Ieptb", "Dtb", age] +   
            transition["Isnsc", "Dtb", age] +  
            transition["Isnc", "Dtb", age] +    
            transition["Ispsc", "Dtb", age] +   
            transition["Ispc", "Dtb", age]      
        )
        for (fr in mortality_pathway_from) {
          pk <- paste0(fr, "_to_Dtb")
          mortality_pathway_year[pk] <- mortality_pathway_year[pk] + transition[fr, "Dtb", age]
        }
      }
      
      # update compartments ----  //
      for (age in 1:agegroups) {
        S[age] <- S[age]-sum(transition["S",,age])+sum(transition[,"S",age])
        Lf[age] <- Lf[age] - sum(transition["Lf", , age]) + sum(transition[ , "Lf", age])
        Ls[age] <- Ls[age] - sum(transition["Ls", , age]) + sum(transition[ , "Ls", age])
        C[age] <- C[age] - sum(transition["C", , age]) + sum(transition[ , "C", age])
        Ieptb[age] <- Ieptb[age] - sum(transition["Ieptb", , age]) + sum(transition[ , "Ieptb", age])
        Isnsc[age] <- Isnsc[age] - sum(transition["Isnsc", , age]) + sum(transition[ , "Isnsc", age])
        Isnc[age] <- Isnc[age] - sum(transition["Isnc", , age]) + sum(transition[ , "Isnc", age])
        Ispsc[age] <- Ispsc[age] - sum(transition["Ispsc", , age]) + sum(transition[ , "Ispsc", age])
        Ispc[age] <- Ispc[age] - sum(transition["Ispc", , age]) + sum(transition[ , "Ispc", age])
        R[age] <- R[age] - sum(transition["R", , age]) + sum(transition[ , "R", age])
        Sv[age] <- Sv[age] - sum(transition["Sv", , age]) + sum(transition[ , "Sv", age])
        Rv[age] <- Rv[age] - sum(transition["Rv", , age]) + sum(transition[ , "Rv", age])
        Cv[age] <- Cv[age] - sum(transition["Cv", , age]) + sum(transition[ , "Cv", age])
        Lfp1[age] <- Lfp1[age] - sum(transition["Lfp1", , age]) + sum(transition[ , "Lfp1", age])
        Lfp2[age] <- Lfp2[age] - sum(transition["Lfp2", , age]) + sum(transition[ , "Lfp2", age])
        Lsp[age] <- Lsp[age] - sum(transition["Lsp", , age]) + sum(transition[ , "Lsp", age])
        Lfv1[age] <- Lfv1[age] - sum(transition["Lfv1", , age]) + sum(transition[ , "Lfv1", age])
        Lfv2[age] <- Lfv2[age] - sum(transition["Lfv2", , age]) + sum(transition[ , "Lfv2", age])
        Lsv[age] <- Lsv[age] - sum(transition["Lsv", , age]) + sum(transition[ , "Lsv", age])

      }  
      
      
      
    }
    
    total_population_g1 <- 0
    total_population_g2 <- 0
    total_population_g3 <- 0
    for (age in 1:agegroups) {
      if (age>=1&age<=15) {
        total_population_g1 <- total_population_g1+S[age]+C[age]+Lf[age]+Ls[age]+Ieptb[age]+Isnsc[age]+Isnc[age]+Ispc[age]+Ispsc[age]+R[age]+Sv[age]+Rv[age]+Cv[age]+Lfp1[age]+Lfp2[age]+Lsp[age]+Lfv1[age]+Lfv2[age]+Lsv[age]
      } else if (age >=16 & age <=65) {
        total_population_g2 <- total_population_g2+S[age]+C[age]+Lf[age]+Ls[age]+Ieptb[age]+Isnsc[age]+Isnc[age]+Ispc[age]+Ispsc[age]+R[age]+Sv[age]+Rv[age]+Cv[age]+Lfp1[age]+Lfp2[age]+Lsp[age]+Lfv1[age]+Lfv2[age]+Lsv[age]
      } else  total_population_g3 <- total_population_g3+S[age]+C[age]+Lf[age]+Ls[age]+Ieptb[age]+Isnsc[age]+Isnc[age]+Ispc[age]+Ispsc[age]+R[age]+Sv[age]+Rv[age]+Cv[age]+Lfp1[age]+Lfp2[age]+Lsp[age]+Lfv1[age]+Lfv2[age]+Lsv[age]
    }
    total_population <- total_population_g1+total_population_g2+total_population_g3

    if (year >= 1L) {
      for (jj in seq_along(compartment_year_names)) {
        nm <- compartment_year_names[jj]
        simu_compartment_n[year, jj] <- sum(get(nm))
      }
    }

    if (total_population < 0) {
      error <- c(error,paste0("total_population < 0, year = ",year))
    }
    if (year >=1) { 
      simu_incidence <- rbind(simu_incidence,data_frame(year=year,
                                                        incidence_rate = 1e5*incidencerateyear/total_population,
                                                        incidence_number = incidencerateyear))
      simu_mortality <- rbind(simu_mortality,data_frame(year=year,
                                                        mortality_rate = 1e5*mortalityrateyear/total_population,
                                                        mortality_number = mortalityrateyear))
    }

    incidence_pathway_total <- sum(incidence_pathway_year)
    incidence_pathway_percent <- if (incidence_pathway_total > 0) {
      incidence_pathway_year / incidence_pathway_total
    } else {
      rep(0, length(incidence_pathway_year))
    }
    simu_incidence_distribution <- rbind(
      simu_incidence_distribution,
      data_frame(
        year = rep(year, length(incidence_pathway_year)),
        pathway = names(incidence_pathway_year),
        number = as.numeric(incidence_pathway_year),
        percent = as.numeric(incidence_pathway_percent)
      )
    )
    mortality_pathway_total <- sum(mortality_pathway_year)
    mortality_pathway_percent <- if (mortality_pathway_total > 0) {
      mortality_pathway_year / mortality_pathway_total
    } else {
      rep(0, length(mortality_pathway_year))
    }
    simu_mortality_distribution <- rbind(
      simu_mortality_distribution,
      data_frame(
        year = rep(year, length(mortality_pathway_year)),
        pathway = names(mortality_pathway_year),
        number = as.numeric(mortality_pathway_year),
        percent = as.numeric(mortality_pathway_percent)
      )
    )
    if (year >= 1) {
      n_sc_15p <- sum(Isnsc[16:agegroups] + Ispsc[16:agegroups])
      n_ptb_15p <- n_sc_15p + sum(Isnc[16:agegroups] + Ispc[16:agegroups])
      n_sc_sp_15p <- sum(Ispsc[16:agegroups])
      n_ptb_sp_15p <- n_sc_sp_15p + sum(Ispc[16:agegroups])
      n_sc_15_59 <- sum(Isnsc[16:60] + Ispsc[16:60])
      n_ptb_15_59 <- n_sc_15_59 + sum(Isnc[16:60] + Ispc[16:60])
      n_sc_60p <- sum(Isnsc[61:agegroups] + Ispsc[61:agegroups])
      n_ptb_60p <- n_sc_60p + sum(Isnc[61:agegroups] + Ispc[61:agegroups])
      year_subclinical_proportion <- rbind(year_subclinical_proportion,
                                      data_frame(year = year, type = "ptb", age = "15+",
                                                 proportion = if (n_ptb_15p > 0) n_sc_15p / n_ptb_15p else 0,
                                                 number = n_sc_15p))
      year_subclinical_proportion <- rbind(year_subclinical_proportion,
                                      data_frame(year = year, type = "ptb-sp", age = "15+",
                                                 proportion = if (n_ptb_sp_15p > 0) n_sc_sp_15p / n_ptb_sp_15p else 0,
                                                 number = n_sc_sp_15p))
      year_subclinical_proportion <- rbind(year_subclinical_proportion,
                                      data_frame(year = year, type = "ptb", age = "15-59",
                                                 proportion = if (n_ptb_15_59 > 0) n_sc_15_59 / n_ptb_15_59 else 0,
                                                 number = n_sc_15_59))
      year_subclinical_proportion <- rbind(year_subclinical_proportion,
                                      data_frame(year = year, type = "ptb", age = "60+",
                                                 proportion = if (n_ptb_60p > 0) n_sc_60p / n_ptb_60p else 0,
                                                 number = n_sc_60p))
    }

  }
  
  
  
  ## Long-format compartment stocks and year-over-year change 
  total_pop_year <- rowSums(simu_compartment_n)
  ny <- n_model_years
  nc <- length(compartment_year_names)
  yr_vec <- rep(seq_len(ny), times = nc)
  compartment_vec <- rep(compartment_year_names, each = ny)
  n_tot_vec <- as.vector(simu_compartment_n)
  total_rep <- rep(total_pop_year, each = nc)
  p_tot_vec <- ifelse(total_rep > 0, n_tot_vec / total_rep, NA_real_)
  delta_vec <- rep(NA_real_, length(n_tot_vec))
  for (j in seq_len(nc)) {
    ix <- (j - 1L) * ny + seq_len(ny)
    v <- n_tot_vec[ix]
    delta_vec[ix] <- c(NA_real_, diff(v))
  }
  simu_compartment_timeseries <- data_frame(
    year = yr_vec,
    compartment = compartment_vec,
    n_total = n_tot_vec,
    p_total = p_tot_vec,
    delta_n = delta_vec
  )

  # Kept for npi_sim: incidence, mortality, compartments, pathway dists, yearly subclinical
  simu_result <- list(
            simu_incidence,
            simu_mortality,
            simu_compartment_timeseries,
            simu_incidence_distribution,
            year_subclinical_proportion,
            simu_mortality_distribution)
  return(simu_result)
}