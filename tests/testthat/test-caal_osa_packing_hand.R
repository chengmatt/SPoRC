# The conditional age-at-length observations packed for one step ahead residuals, against counts worked out by hand
# (exact), i.e. the order of the groups, the joint, split and aggregated forms, a group in the second season, and the
# label of every packed value.

library(SPoRC)
library(testthat)

# Setup ----------------------------------------------------------------------

# two regions, two years, two seasons, two length bins, three ages, two sexes, two fleets
caal_pack <- list(n_regions = 2, n_yrs = 2, n_seas = 2, n_lens = 2, n_ages = 3, n_sexes = 2, n_fleets = 2, addtocomp = 1e-3)

set.seed(4)
caal_pack$Obs <- array(stats::runif(2 * 2 * 2 * 2 * 3 * 2 * 2, 0.05, 1), dim = c(2, 2, 2, 2, 3, 2, 2)) # [region, year, season, length, age, sex, fleet]
caal_pack$ISS <- array(seq(40, 135, length.out = 64), dim = c(2, 2, 2, 2, 2, 2)) # [region, year, season, length, sex, fleet]
caal_pack$Wt <- array(seq(0.5, 1.5, length.out = 64), dim = c(2, 2, 2, 2, 2, 2))

# fleet 1 is joint by sex in year 1 and aggregated in year 2, a multinomial. fleet 2 is split by sex, a Dirichlet multinomial
caal_pack$Type <- matrix(c(2, 0, 1, 1), nrow = 2) # [year, fleet]
caal_pack$LikeType <- c(0, 1)

# the groups observed [region, year, season, length, fleet]
caal_pack$Use <- array(0, dim = c(2, 2, 2, 2, 2))
caal_pack$Use[,1,1,1,1] <- 1 # year 1, fleet 1, season 1, length 1, both regions
caal_pack$Use[2,1,2,2,1] <- 1 # year 1, fleet 1, season 2, length 2, region 2 only
caal_pack$Use[,1,2,1,2] <- 1 # year 1, fleet 2, season 2, length 1, both regions
caal_pack$Use[1,2,1,2,1] <- 1 # year 2, fleet 1, season 1, length 2, region 1

caal_pack_run <- function(return_labels) {
  SPoRC:::pack_caal_osa(ObsArr = caal_pack$Obs, ISSArr = caal_pack$ISS, WtArr = caal_pack$Wt, UseArr = caal_pack$Use,
                        TypeMat = caal_pack$Type, LikeTypeVec = caal_pack$LikeType,
                        n_yrs = caal_pack$n_yrs, n_seas = caal_pack$n_seas, n_lens = caal_pack$n_lens,
                        n_fleets = caal_pack$n_fleets, n_sexes = caal_pack$n_sexes, addtocomp = caal_pack$addtocomp,
                        return_labels = return_labels)
}

# counts from observed values, i.e. proportions with the small constant, times the sample size
caal_pack_counts <- function(values, sample_size) {
  round((values + caal_pack$addtocomp) / sum(values + caal_pack$addtocomp) * sample_size)
}

# joint by sex, so one sample over the ages of both sexes, weighted, with the first sex's sample size
caal_pack_joint <- function(r, y, seas, l, f) {
  caal_pack_counts(c(caal_pack$Obs[r,y,seas,l,,1,f], caal_pack$Obs[r,y,seas,l,,2,f]), caal_pack$ISS[r,y,seas,l,1,f] * caal_pack$Wt[r,y,seas,l,1,f])
}

# Tests ----------------------------------------------------------------------

test_that("the packed conditional age-at-length counts are the hand counts in year, fleet, season, length order", {

  packed <- caal_pack_run(return_labels = FALSE)

  # group 1, year 1 fleet 1 season 1 length 1, is joint by sex in both regions, stored region fastest
  joint_r1 <- caal_pack_joint(r = 1, y = 1, seas = 1, l = 1, f = 1)
  joint_r2 <- caal_pack_joint(r = 2, y = 1, seas = 1, l = 1, f = 1)
  group_1 <- as.vector(rbind(joint_r1, joint_r2))

  # group 2, year 1 fleet 1 season 2 length 2, is joint by sex in region 2 alone
  group_2 <- caal_pack_joint(r = 2, y = 1, seas = 2, l = 2, f = 1)

  # group 3, year 1 fleet 2 season 2 length 1, has each region and sex its own sample, unweighted
  group_3 <- array(0, dim = c(2, 3, 2)) # [region, age, sex]
  for(r in 1:2) {
    for(s in 1:2) {
      group_3[r,,s] <- caal_pack_counts(caal_pack$Obs[r,1,2,1,,s,2], caal_pack$ISS[r,1,2,1,s,2])
    } # end s loop
  } # end r loop

  # group 4, year 2 fleet 1 season 1 length 2, is aggregated, the first sex of region 1, weighted
  group_4 <- caal_pack_counts(caal_pack$Obs[1,2,1,2,,1,1], caal_pack$ISS[1,2,1,2,1,1] * caal_pack$Wt[1,2,1,2,1,1])

  expect_equal(packed, c(group_1, group_2, as.vector(group_3), group_4))
  expect_length(packed, 12 + 6 + 12 + 3)

  # the counts are whole fish and each sample adds up to its sample size, within the rounding of each age
  expect_equal(packed, round(packed))
  expect_lt(abs(sum(joint_r1) - caal_pack$ISS[1,1,1,1,1,1] * caal_pack$Wt[1,1,1,1,1,1]), 3)
  expect_lt(abs(sum(group_3[2,,2]) - caal_pack$ISS[2,1,2,1,2,2]), 2)

})

test_that("every packed value is labeled with where it came from", {

  packed <- caal_pack_run(return_labels = TRUE)
  labels <- packed$labels
  expect_equal(nrow(labels), length(packed$vec))
  expect_equal(packed$vec, caal_pack_run(return_labels = FALSE))

  # group 1 is rows 1 to 12, with region fastest, then age, then sex
  group_1 <- labels[1:12,]
  expect_equal(group_1$region, rep(c(1, 2), times = 6))
  expect_equal(group_1$bin, rep(rep(1:3, each = 2), times = 2))
  expect_equal(group_1$sex, rep(1:2, each = 6))
  expect_true(all(group_1$year == 1 & group_1$season == 1 & group_1$len == 1 & group_1$fleet == 1 & group_1$comp_type == 2))
  # joint by sex is one sample per region, so only the last age of the last sex is set by the others
  expect_equal(group_1$last_in_group, c(rep(FALSE, 10), TRUE, TRUE))

  # group 2 is rows 13 to 18, for region 2 alone in the second season
  group_2 <- labels[13:18,]
  expect_true(all(group_2$region == 2 & group_2$season == 2 & group_2$len == 2))
  expect_equal(group_2$last_in_group, c(rep(FALSE, 5), TRUE))

  # group 3 is rows 19 to 30, split by sex, so the last age of each region and sex is set by the others
  group_3 <- labels[19:30,]
  expect_true(all(group_3$fleet == 2 & group_3$season == 2 & group_3$len == 1 & group_3$likelihood_type == 1))
  expect_equal(group_3$last_in_group, rep(c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE), times = 2))

  # group 4 is rows 31 to 33, aggregated
  group_4 <- labels[31:33,]
  expect_true(all(group_4$region == 1 & group_4$sex == 1 & group_4$year == 2 & group_4$comp_type == 0))
  expect_equal(group_4$bin, 1:3)
  expect_equal(group_4$last_in_group, c(FALSE, FALSE, TRUE))

})

test_that("nothing is packed when no fleet has conditional age-at-length observations", {

  no_use <- caal_pack$Use * 0
  expect_null(SPoRC:::pack_caal_osa(ObsArr = caal_pack$Obs, ISSArr = caal_pack$ISS, WtArr = caal_pack$Wt, UseArr = no_use,
                                    TypeMat = caal_pack$Type, LikeTypeVec = caal_pack$LikeType,
                                    n_yrs = caal_pack$n_yrs, n_seas = caal_pack$n_seas, n_lens = caal_pack$n_lens,
                                    n_fleets = caal_pack$n_fleets, n_sexes = caal_pack$n_sexes, addtocomp = caal_pack$addtocomp))

})
