# Author: Keith Widaman, Ph.D.
# University of California Riverside
#------------------------------------------------------------------------------------#
library(lavaan)                                   # activate                         #
library(psych)                                    # desired packages                 #
library(GPArotation)                                                                 #
#------------------------------------------------------------------------------------#
#                                                 # set working directory, if needed #
# setwd('D:/Dropbox/.../sameroff/lavaan')         # not needed for this script file  #
#------------------------------------------------------------------------------------#

cor_mat = matrix(
c(
  1.0000, 0.6300, 0.4500, 0.4860, 0.3780, 0.2700, 0.2916, 0.2268, 0.1620,
  0.6300, 1.0000, 0.3500, 0.3780, 0.2940, 0.2100, 0.2268, 0.1764, 0.1260,
  0.4500, 0.3500, 1.0000, 0.2700, 0.2100, 0.1500, 0.1620, 0.1260, 0.0900,
  0.4860, 0.3780, 0.2700, 1.0000, 0.6300, 0.4500, 0.4860, 0.3780, 0.2700,
  0.3780, 0.2940, 0.2100, 0.6300, 1.0000, 0.3500, 0.3780, 0.2940, 0.2100,
  0.2700, 0.2100, 0.1500, 0.4500, 0.3500, 1.0000, 0.2700, 0.2100, 0.1500,
  0.2916, 0.2268, 0.1620, 0.4860, 0.3780, 0.2700, 1.0000, 0.6300, 0.4500,
  0.2268, 0.1764, 0.1260, 0.3780, 0.2940, 0.2100, 0.6300, 1.0000, 0.3500,
  0.1620, 0.1260, 0.0900, 0.2700, 0.2100, 0.1500, 0.4500, 0.3500, 1.0000 ),
  nrow = 9, ncol = 9, byrow = TRUE )

# SET SDs TO NON-UNIT VALUES TO MAKE THINGS CLEARER
sd_mat = diag(c(3.0000, 4.0000, 5.0000, 3.0000, 4.0000, 5.0000, 3.0000, 4.0000, 5.0000 ) )

mycov = sd_mat %*% cor_mat %*% sd_mat
mycov

rownames(mycov) = c( 'x1' , 'x2' , 'x3' , 'm1' , 'm2' , 'm3' ,'y1' , 'y2' , 'y3' )
colnames(mycov) = c( 'x1' , 'x2' , 'x3' , 'm1' , 'm2' , 'm3' ,'y1' , 'y2' , 'y3' )
mycov

mymean = matrix(c( 0.0 , 0.0 , 0.0 , 0.0 , 0.0 , 0.0 , 0.0 , 0.0 , 0.0 ),
                nrow = 1, ncol = 9, byrow = TRUE)
colnames(mymean) = c( 'x1' , 'x2' , 'x3' , 'm1' , 'm2' , 'm3' ,'y1' , 'y2' , 'y3' )
mymean 

#------------------------------------------------------------------------------------#
# Mediation models
#------------------------------------------------------------------------------------#
# IMPORTANT NOTE: USING lavaan FITTING FUNCTION IN lavaan                            #
#------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------#
# Model #1: Model with 9 inidicators, estimate 3 paths: x -> m, x -> y, m -> y
#   Look at Std.all estimates -- you got the right answer
#      loadings of .9, .7, and .5 on each latent variable
#      x -> m = .60
#      x -> y = .00
#      m -> y = .60
#------------------------------------------------------------------------------------#
mod01 = '
   # loadings of manifest variables
     x =~ x1 + x2 + x3
     m =~ m1 + m2 + m3
     y =~ y1 + y2 + y3

   # unique variances of manifest variables
     x1 ~~ x1
     x2 ~~ x2
     x3 ~~ x3
     m1 ~~ m1
     m2 ~~ m2
     m3 ~~ m3
     y1 ~~ y1
     y2 ~~ y2
     y3 ~~ y3

   # intercepts of manifest variables
     x1 ~  1
     x2 ~  1
     x3 ~  1
     m1 ~  1
     m2 ~  1
     m3 ~  1
     y1 ~  1
     y2 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m
          '
fit.mod01 = lavaan(model = mod01, sample.cov = mycov, sample.mean = mymean,
                   sample.nobs = 1000)
summary(fit.mod01, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod01)

#------------------------------------------------------------------------------------#
# Model #2: Model -- 7 inidicators, estimate x -> m, x -> y, m -> y
#  Have only third indicator of mediator, m3
#    with single indicator latent variable (LV), if LV mean fixed at 0, and
#      LV variance fixed at 1.0, need to fix unique variance to some value,
#      and then estimate MV loading and MV intercept, so
#    Fix unique variance of m3 at 0 (AS IMPLICITLY DONE WITH STANDARD REGRESSION)
#
#  Model fits perfectly, with chi-square of zero, BUT
#  Look at Std.all estimates -- you got some right, some wrong answers
#      loadings of .9, .7, and .5 on x and y (good!)
#      x -> m = .30  wrong!
#      x -> y = .30  wrong!
#      m -> y = .21  wrong!
#------------------------------------------------------------------------------------#
mod02 = '
   # loadings of manifest variables
     x =~ x1 + x2 + x3
     m =~ m3                    # freely estimate loading on m
     y =~ y1 + y2 + y3

   # unique variances of manifest variables
     x1 ~~ x1
     x2 ~~ x2
     x3 ~~ x3
     m3 ~~ 0*m3                 # fix unique variance of m3 at 0
     y1 ~~ y1
     y2 ~~ y2
     y3 ~~ y3

   # intercepts of manifest variables
     x1 ~  1
     x2 ~  1
     x3 ~  1
     m3 ~  1                    # freely estimate m3 intercept
     y1 ~  1
     y2 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1                   # fix m LV mean at 0
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m             # fix m LV variance at 1
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m
          '
fit.mod02 = lavaan(model = mod02, sample.cov = mycov, sample.mean = mymean,
                   sample.nobs = 1000)
summary(fit.mod02, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod02)


#------------------------------------------------------------------------------------#
# Model #3: Model -- 7 inidicators, estimate x -> m, x -> y, m -> y
#  Have only third indicator of mediator, m3
#    with single indicator latent variable (LV), if LV mean fixed at 0, and
#      LV variance fixed at 1.0, need to fix unique variance to some value,
#      and then estimate MV loading and MV intercept, so
#    Fix unique variance of m3 at .20 X VARIANCE of m3, correcting for unreliability, 
#      assuming reliability of m3 = .80 (pretty high), so 20% of its variance is error
#
#  Model fits perfectly, with chi-square of zero, BUT
#  Look at Std.all estimates -- you got some right, some wrong answers
#      loadings of .9, .7, and .5 on x and y (good!)
#      x -> m = .335  wrong!
#      x -> y = .279  wrong!
#      m -> y = .242  wrong!
#------------------------------------------------------------------------------------#
mod03 = '
   # loadings of manifest variables
     x =~ x1 + x2 + x3
     m =~ m3                    # freely estimate loading on m
     y =~ y1 + y2 + y3

   # unique variances of manifest variables
     x1 ~~ x1
     x2 ~~ x2
     x3 ~~ x3
     m3 ~~ 5.0*m3               # fix unique variance of m3 at .20 x m3 variance of 25
     y1 ~~ y1
     y2 ~~ y2
     y3 ~~ y3

   # intercepts of manifest variables
     x1 ~  1
     x2 ~  1
     x3 ~  1
     m3 ~  1                    # freely estimate m3 intercept
     y1 ~  1
     y2 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1                   # fix m LV mean at 0
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m             # fix m LV variance at 1
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m
          '
fit.mod03 = lavaan(model = mod03, sample.cov = mycov, sample.mean = mymean,
                   sample.nobs = 1000)
summary(fit.mod03, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod03)



#------------------------------------------------------------------------------------#
# Model #4: Model -- 7 inidicators, estimate x -> m, x -> y, m -> y
#  Have only third indicator of mediator, m3
#    with single indicator latent variable (LV), if LV mean fixed at 0, and
#      LV variance fixed at 1.0, need to fix unique variance to some value,
#      and then estimate MV loading and MV intercept, so
#    Fix unique variance of m3 at .75 x VARIANCE of m3, correcting for construct 
#      irrelevant variance (WHERE DO WE GET THIS ???  GOOD QUESTION !!!)
#
#  Model fits perfectly, with chi-square of zero, AND
#  Look at Std.all estimates -- you get all correct answers
#      loadings of .9, .7, and .5 on x and y (good!)
#      loading  of .5 on m
#      x -> m = .60  (within rounding error)
#      x -> y = .00  (within rounding error)
#      m -> y = .60  (within rounding error)
#------------------------------------------------------------------------------------#
mod04 = '
   # loadings of manifest variables
     x =~ x1 + x2 + x3
     m =~ m3                    # freely estimate loading on m
     y =~ y1 + y2 + y3

   # unique variances of manifest variables
     x1 ~~ x1
     x2 ~~ x2
     x3 ~~ x3
     m3 ~~ 18.75*m3             # fix unique variance of m3 at .75 X VARIANCE of m3
     y1 ~~ y1
     y2 ~~ y2
     y3 ~~ y3

   # intercepts of manifest variables
     x1 ~  1
     x2 ~  1
     x3 ~  1
     m3 ~  1                    # freely estimate m3 intercept
     y1 ~  1
     y2 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1                   # fix m LV mean at 0
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m             # fix m LV variance at 1
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m
          '
fit.mod04 = lavaan(model = mod04, sample.cov = mycov, sample.mean = mymean,
                   sample.nobs = 1000)
summary(fit.mod04, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod04)

#------------------------------------------------------------------------------------#
# NOW FIT FULL MEDIATION MODEL, SETTING X -> Y = 0 (to test full mediation)
#------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------#
# Model #1a: Model with 9 inidicators, estimate 2 paths: x -> m, m -> y
#   Look at Std.all estimates -- you got the right answer
#      loadings of .9, .7, and .5 on each latent variable
#      x -> m = .60
#      x -> y = .00  fixed at this value
#      m -> y = .60
#------------------------------------------------------------------------------------#
mod01a = '
   # loadings of manifest variables
     x =~ x1 + x2 + x3
     m =~ m1 + m2 + m3
     y =~ y1 + y2 + y3

   # unique variances of manifest variables
     x1 ~~ x1
     x2 ~~ x2
     x3 ~~ x3
     m1 ~~ m1
     m2 ~~ m2
     m3 ~~ m3
     y1 ~~ y1
     y2 ~~ y2
     y3 ~~ y3

   # intercepts of manifest variables
     x1 ~  1
     x2 ~  1
     x3 ~  1
     m1 ~  1
     m2 ~  1
     m3 ~  1
     y1 ~  1
     y2 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ 0*x + m            # FIXING x -> y TO ZERO
          '
fit.mod01a = lavaan(model = mod01a, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod01a, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod01a)

#------------------------------------------------------------------------------------#
# Model #2a: Model -- 7 inidicators, estimate x -> m, m -> y
#  Have only third indicator of mediator, m3
#    with single indicator latent variable (LV), if LV mean fixed at 0, and
#      LV variance fixed at 1.0, need to fix unique variance to some value,
#      and then estimate MV loading and MV intercept, so
#    Fix unique variance of m3 at 0 (AS IMPLICITLY DONE WITH STANDARD REGRESSION)
#
#  Model does NOT fit perfectly, with chi-square 63.33 with 13 df
#  Look at Std.all estimates -- you got some right, some wrong answers
#      loadings of .9, .7, and .5 on x and y (good!)
#      x -> m = .30  wrong!
#      x -> y = .00  FIXED AT THIS VALUE
#      m -> y = .30  wrong!
#------------------------------------------------------------------------------------#
mod02a = '
   # loadings of manifest variables
     x =~ x1 + x2 + x3
     m =~ m3                    # freely estimate loading on m
     y =~ y1 + y2 + y3

   # unique variances of manifest variables
     x1 ~~ x1
     x2 ~~ x2
     x3 ~~ x3
     m3 ~~ 0*m3                 # fix unique variance of m3 at 0
     y1 ~~ y1
     y2 ~~ y2
     y3 ~~ y3

   # intercepts of manifest variables
     x1 ~  1
     x2 ~  1
     x3 ~  1
     m3 ~  1                    # freely estimate m3 intercept
     y1 ~  1
     y2 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1                   # fix m LV mean at 0
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m             # fix m LV variance at 1
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ 0*x + m
          '
fit.mod02a = lavaan(model = mod02a, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod02a, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod02a)


#------------------------------------------------------------------------------------#
# Model #3a: Model -- 7 inidicators, estimate x -> m, m -> y
#  Have only third indicator of mediator, m3
#    with single indicator latent variable (LV), if LV mean fixed at 0, and
#      LV variance fixed at 1.0, need to fix unique variance to some value,
#      and then estimate MV loading and MV intercept, so
#    Fix unique variance of m3 at .20 X VARIANCE of m3, correcting for unreliability, 
#      assuming reliability of m3 = .80 (pretty high), so 20% of its variance is error
#
#  Model does NOT fit perfectly, with chi-square of 52.83 with 13 df
#  Look at Std.all estimates -- you got some right, some wrong answers
#      loadings of .9, .7, and .5 on x and y (good!)
#      x -> m = .356  wrong!
#      x -> y = .000  FIXED AT THIS VALUE
#      m -> y = .356  wrong!
#------------------------------------------------------------------------------------#
mod03a = '
   # loadings of manifest variables
     x =~ x1 + x2 + x3
     m =~ m3                    # freely estimate loading on m
     y =~ y1 + y2 + y3

   # unique variances of manifest variables
     x1 ~~ x1
     x2 ~~ x2
     x3 ~~ x3
     m3 ~~ 5.0*m3               # fix unique variance of m3 at .20 x m3 variance of 25
     y1 ~~ y1
     y2 ~~ y2
     y3 ~~ y3

   # intercepts of manifest variables
     x1 ~  1
     x2 ~  1
     x3 ~  1
     m3 ~  1                    # freely estimate m3 intercept
     y1 ~  1
     y2 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1                   # fix m LV mean at 0
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m             # fix m LV variance at 1
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ 0*x + m
          '
fit.mod03a = lavaan(model = mod03a, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod03a, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod03a)


#------------------------------------------------------------------------------------#
# Model #4a: Model -- 7 inidicators, estimate x -> m, m -> y
#  Have only third indicator of mediator, m3
#    with single indicator latent variable (LV), if LV mean fixed at 0, and
#      LV variance fixed at 1.0, need to fix unique variance to some value,
#      and then estimate MV loading and MV intercept, so
#    Fix unique variance of m3 at .75 x VARIANCE of m3, correcting for construct 
#      irrelevant variance (WHERE DO WE GET THIS ???  GOOD QUESTION !!!)
#
#  Model fits perfectly, with chi-square of zero, AND
#  Look at Std.all estimates -- you get all correct answers
#      loadings of .9, .7, and .5 on x and y (good!)
#      loading  of .5 on m
#      x -> m = .60  CORRECT
#      x -> y = .00  FIXED AT THIS VALUE
#      m -> y = .60  CORRECT
#------------------------------------------------------------------------------------#
mod04a = '
   # loadings of manifest variables
     x =~ x1 + x2 + x3
     m =~ m3                    # freely estimate loading on m
     y =~ y1 + y2 + y3

   # unique variances of manifest variables
     x1 ~~ x1
     x2 ~~ x2
     x3 ~~ x3
     m3 ~~ 18.75*m3             # fix unique variance of m3 at .75 X VARIANCE of m3
     y1 ~~ y1
     y2 ~~ y2
     y3 ~~ y3

   # intercepts of manifest variables
     x1 ~  1
     x2 ~  1
     x3 ~  1
     m3 ~  1                    # freely estimate m3 intercept
     y1 ~  1
     y2 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1                   # fix m LV mean at 0
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m             # fix m LV variance at 1
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ 0*x + m
          '
fit.mod04a = lavaan(model = mod04a, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod04a, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod04a)


#------------------------------------------------------------------------------------#
# NOW A MISCELLANEOUS MODEL OR TWO
#------------------------------------------------------------------------------------#
# Single-indicator models using 
#------------------------------------------------------------------------------------#

#------------------------------------------------------------------------------------#
# First, use x1(good), m3(poor), y1(good) 
#    assume variables have no error variance (implicit in regression analysis)
#    and get the wrong answers all around
#------------------------------------------------------------------------------------#
mod01b = '
   # loadings of manifest variables
     x =~ x1 
     m =~ m3
     y =~ y1 

   # unique variances of manifest variables
     x1 ~~ 0*x1
     m3 ~~ 0*m3
     y1 ~~ 0*y1

   # intercepts of manifest variables
     x1 ~  1
     m3 ~  1
     y1 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m            
          '
fit.mod01b = lavaan(model = mod01b, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod01b, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod01b)

#------------------------------------------------------------------------------------#
# Next, use x1(good), m3(poor), y1(good)
#    Correct for construct irrelevant variance
#    Get the right answers of x -> y = 0, x -> m = .6, m -> y = .6
#------------------------------------------------------------------------------------#
mod02b = '
   # loadings of manifest variables
     x =~ x1 
     m =~ m3
     y =~ y1 

   # unique variances of manifest variables
     x1 ~~  1.71*x1               # (1 - .81) * variance of  9
     m3 ~~ 18.75*m3               # (1 - .25) * variance of 25
     y1 ~~  1.71*y1               # (1 - .81) * variance of  9

   # intercepts of manifest variables
     x1 ~  1
     m3 ~  1
     y1 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m            
          '
fit.mod02b = lavaan(model = mod02b, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod02b, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod02b)

#------------------------------------------------------------------------------------#
# Next, use x3(poor), m3(poor), y3(poor)
#    Assume perfect reliability of manifest variables
#    Get poor answers to major questions
#------------------------------------------------------------------------------------#
mod03b = '
   # loadings of manifest variables
     x =~ x3 
     m =~ m3
     y =~ y3 

   # unique variances of manifest variables
     x3 ~~  0*x3               
     m3 ~~  0*m3               
     y3 ~~  0*y3               

   # intercepts of manifest variables
     x3 ~  1
     m3 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m            
          '
fit.mod03b = lavaan(model = mod03b, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod03b, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod03b)

#------------------------------------------------------------------------------------#
# Next, use x3(poor), m3(poor), y3(poor)
#    Correct for construct irrelevant variance
#    Recover the population parameters!!!
#------------------------------------------------------------------------------------#
mod04b = '
   # loadings of manifest variables
     x =~ x3 
     m =~ m3
     y =~ y3 

   # unique variances of manifest variables
     x3 ~~  18.75*x3               
     m3 ~~  18.75*m3               
     y3 ~~  18.75*y3               

   # intercepts of manifest variables
     x3 ~  1
     m3 ~  1
     y3 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m            
          '
fit.mod04b = lavaan(model = mod04b, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod04b, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod04b)

#------------------------------------------------------------------------------------#
# Finally, use only good indicators: x1(good), m1(good), y1(good) 
#    assume variables have no error variance (implicit in regression analysis)
#    Get close to the correct answer
#------------------------------------------------------------------------------------#
mod05b = '
   # loadings of manifest variables
     x =~ x1 
     m =~ m1
     y =~ y1 

   # unique variances of manifest variables
     x1 ~~ 0*x1
     m1 ~~ 0*m1
     y1 ~~ 0*y1

   # intercepts of manifest variables
     x1 ~  1
     m1 ~  1
     y1 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m            
          '
fit.mod05b = lavaan(model = mod05b, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod05b, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod05b)

#------------------------------------------------------------------------------------#
# Finally, use only good indicators: x1(good), m1(good), y1(good) 
#    Correct for unreliability, where reliability = .90
#    Get almost the right answers
#------------------------------------------------------------------------------------#
mod06b = '
   # loadings of manifest variables
     x =~ x1 
     m =~ m1
     y =~ y1 

   # unique variances of manifest variables
     x1 ~~ 0.90*x1              # (1 - .90) * variance of 9
     m1 ~~ 0.90*m1              # (1 - .90) * variance of 9
     y1 ~~ 0.90*y1              # (1 - .90) * variance of 9

   # intercepts of manifest variables
     x1 ~  1
     m1 ~  1
     y1 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m            
          '
fit.mod06b = lavaan(model = mod06b, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod06b, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod06b)


#------------------------------------------------------------------------------------#
# Finally, use only good indicators: x1(good), m1(good), y1(good) 
#    Correct for construct irrelevant variance
#    Recover the population parameters !!!
#------------------------------------------------------------------------------------#
mod07b = '
   # loadings of manifest variables
     x =~ x1 
     m =~ m1
     y =~ y1 

   # unique variances of manifest variables
     x1 ~~ 1.71*x1              # (1 - .81) * variance of 9
     m1 ~~ 1.71*m1              # (1 - .81) * variance of 9
     y1 ~~ 1.71*y1              # (1 - .81) * variance of 9

   # intercepts of manifest variables
     x1 ~  1
     m1 ~  1
     y1 ~  1

   # means of latent variables
     x  ~ 0*1
     m  ~ 0*1
     y  ~ 0*1

   # variances and covariances of latent variables
     x ~~ 1*x
     m ~~ 0*x + 1*m
     y ~~ 0*x + 0*m + 1*y

   # regressions among latent variables
     m ~ x
     y ~ x + m            
          '
fit.mod07b = lavaan(model = mod07b, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod07b, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod07b)





mod08b = '
   # regressions among latent variables
     m1 ~ x1
     y1 ~ x1 + m1            
          '
fit.mod08b = sem(model = mod08b, sample.cov = mycov, sample.mean = mymean,
                    sample.nobs = 1000)
summary(fit.mod08b, fit.measures = TRUE, standardized = TRUE)
inspect(fit.mod08b)







