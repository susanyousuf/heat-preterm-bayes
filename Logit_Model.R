getwd()
setwd("~/Documents/Beysian Stats/Preterm Birth")
getwd()
library(R2jags)
library(rjags)
library(readr)
births_heat_county_month <- read_csv("data/processed/births_heat_county_month.csv")
View(births_heat_county_month)

model_data <-births_heat_county_month %>%
  filter(preterm_suppr!= TRUE)%>% 
  mutate(county_id = as.integer(factor(fips)))#Drop the suppressed rows

N <- nrow(model_data)
J <- n_distinct(model_data$county_id)

set.seed(2026)
model_data_90 <- list(
  preterm= model_data$preterm,
  births    = model_data$births,
  county_id = model_data$county_id,
  month = model_data$month,
  year_id = model_data$year-2015,
  heatwave_days_p90 = model_data$heatwave_days_p90, 
  N = N,
  J = J)
#Check for heat wave days above 90th
model_logit_90 <- function(){
  for(i in 1:N)
    {preterm[i] ~ dbin (p[i], births[i])
    logit(p[i]) <- alpha[county_id[i]] + beta * heatwave_days_p90[i]+ gamma[month[i]]+delta[year_id[i]]
}
for(j in 1:J) {
  alpha[j]~ dnorm(mu,tau)
  # Each county's baseline log-odds of preterm birth (alpha[j]) is drawn from
  # one shared normal distribution with mean mu and precision tau (partial pooling)
} 
  #month effects
  gamma[1]<-0
  for(m in 2:12) {
    gamma[m] ~dnorm(0,1)
  }
  #year effects, 2016 to 2024
  delta[1] <- 0
  for (t in 2:9) {
    delta[t] ~ dnorm(0, 1)
  }
  mu ~ dnorm(0, 0.01)
  #average baseline log-odds of preterm birth across all counties
  #mean of log odds 0 which  is prob of 50% and SD of 1/ sqrt (0.01) = 10, so wide spread on log-odds scale
  sigma ~ dunif(0,1)
    #how much baseline preterm birth rate varies between the counties 
    #putting a uniform prior of 0(no difference) to 1 (as wide as 1.5%–44% for middle 95% of counties)
    tau <- pow(sigma, -2)
    #Effect of heat on pre-term birth taking from BMJ prior
    beta ~ dnorm(0.0049, 1/pow(0.0018,2))
    #effect of heatwave per day on pre term birth
    #From BMJ journal, 1.16-fold (1.10 to 1.23) during heatwaves, convert 1.16 to log odds and then divide by 30 to get per day effect:0.14842 by 30 we get 0.0049 
    #the SD would be > 
    #log(1.10)  [1] 0.09531018
    #> log(1.23)
    #[1] 0.2070142
    #0.2070142- 0.09531018
    #->0.111704
    #SD= 0.111704 / 3.92
    #=0.02849592
    #Widened for heterogeneity (I² = 44.7%, 6 studies): 0.0285 × √(1 + 6 × 0.447) = 0.0285 × 1.92 ≈ 0.055, allows for the true effect in US counties differing from the average of the six studies.
    #Convert to per day scale by dividing 0.055 by 30 gives us 0.0018
}
heat.params <- c("beta","gamma","delta", "mu", "sigma")   # parameters to monitor
#jags model for 90th percentile
heat.out_90 <- jags(data = model_data_90, inits = NULL, parameters.to.save = heat.params,
                  n.iter = 5000, n.burnin = 2500, n.thin = 5, 
                  model.file= model_logit_90)
print(heat.out_90, digits = 5)

#___________________________________________

model_data_95 <- list(
  preterm= model_data$preterm,
  births    = model_data$births,
  county_id = model_data$county_id,
  month = model_data$month,
  year_id = model_data$year-2015,
  heatwave_days_p95 = model_data$heatwave_days_p95, 
  N = N,
  J = J)

model_logit_95 <- function(){
  for(i in 1:N)
  {preterm[i] ~ dbin (p[i], births[i])
    logit(p[i]) <- alpha[county_id[i]] + beta * heatwave_days_p95[i]+ gamma[month[i]]+delta[year_id[i]]
  }
  for(j in 1:J) {
    alpha[j]~ dnorm(mu,tau)
    # Each county's baseline log-odds of preterm birth (alpha[j]) is drawn from
    # one shared normal distribution with mean mu and precision tau (partial pooling)
  } 
  #month effects
  gamma[1]<-0
  for(m in 2:12) {
    gamma[m] ~dnorm(0,1)
  }
  #year effects, 2016 to 2024
  delta[1] <- 0
  for (t in 2:9) {
    delta[t] ~ dnorm(0, 1)
  }
  mu ~ dnorm(0, 0.01)
  #average baseline log-odds of preterm birth across all counties
  #mean of log odds 0 which  is prob of 50% and SD of 1/ sqrt (0.01) = 10, so wide spread on log-odds scale
  sigma ~ dunif(0,1)
  #how much baseline preterm birth rate varies between the counties 
  #putting a uniform prior of 0(no difference) to 1 (as wide as 1.5%–44% for middle 95% of counties)
  tau <- pow(sigma, -2)
  #Effect of heat on pre-term birth taking from BMJ prior
  beta ~ dnorm(0.0049, 1/pow(0.0018,2))
  #effect of heatwave per day on pre term birth
  #From BMJ journal, 1.16-fold (1.10 to 1.23) during heatwaves, convert 1.16 to log odds and then divide by 30 to get per day effect:0.14842 by 30 we get 0.0049 
  #the SD would be > 
  #log(1.10)  [1] 0.09531018
  #> log(1.23)
  #[1] 0.2070142
  #0.2070142- 0.09531018
  #->0.111704
  #SD= 0.111704 / 3.92
  #=0.02849592
  #Widened for heterogeneity (I² = 44.7%, 6 studies): 0.0285 × √(1 + 6 × 0.447) = 0.0285 × 1.92 ≈ 0.055, allows for the true effect in US counties differing from the average of the six studies.
  #Convert to per day scale by dividing 0.055 by 30 gives us 0.0018
}
heat.params <- c("beta","gamma","delta", "mu", "sigma")   # parameters to monitor
#jags model for 90th percentile
heat.out_95 <- jags(data = model_data_95, inits = NULL, parameters.to.save = heat.params,
                    n.iter = 5000, n.burnin = 2500, n.thin = 5, 
                    model.file= model_logit_95)
print(heat.out_95, digits = 5)

#n.eff values are less idk if thats a proble or not 