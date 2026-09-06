#include <Rcpp.h>
#include <Rmath.h>

using namespace Rcpp;

IntegerVector cmdiff(const int ni, const int narm, const IntegerVector arm) {

  IntegerVector cnarm = rep(0, narm);

  for (int i = 0; i < ni; i++) {
    cnarm(arm(i)) += 1;
  }

  int min_val = Rcpp::min(cnarm);
  int max_val = Rcpp::max(cnarm);

  std::vector<int> min_arms;
  for (int i = 0; i < narm; i++) {
    if (cnarm(i) == min_val) {
      min_arms.push_back(i);
    }
  }

  IntegerVector diff_info(1 + min_arms.size());
  diff_info(0) = max_val - min_val;
  for (size_t i = 0; i < min_arms.size(); i++) {
    diff_info(i + 1) = min_arms[i];
  }

  return diff_info;

}

NumericVector pm(const int narm, const IntegerVector min_arms, const double ptarget) {

  NumericVector prob(narm, 0.0);
  int n_min = min_arms.length();
  double prob_min = ptarget / n_min;
  double prob_other = (1.0 - ptarget) / (narm - n_min);

  std::vector<bool> is_min(narm, false);
  for (int i = 0; i < n_min; i++) {
    is_min[min_arms(i)] = true;
  }

  for (int i = 0; i < narm; i++) {
    if (is_min[i]) {
      prob(i) = prob_min;
    } else {
      prob(i) = prob_other;
    }
  }

  return prob;

}

int imbrange(const IntegerMatrix x, const int ni, const int nj, const int narm,
             const IntegerVector arm) {

  int imb = 0;
  IntegerVector cov;

  for (int j = 0; j < nj; j++) {
    cov = x(_, j);
    IntegerVector lev(narm);
    for (int i = 0; i <= ni; i++) {
      if (cov(i) == cov(ni)) {
        lev(arm(i)) += 1;
      }
    }
    imb += max(lev) - min(lev);
  }

  return imb;

}

IntegerVector sort_rcpp(IntegerVector x) {
  std::vector<double> xt = Rcpp::as< std::vector<double> > (x);
  std::sort(xt.begin(), xt.end());
  return wrap(xt);
}

NumericVector pk(const IntegerVector x, const double ptarget) {

  int count = 0;
  IntegerVector rank = match(x, sort_rcpp(x));
  NumericVector prob(x.length());

  for (int i = 0; i < rank.length(); i++) {
    if (rank(i) == 1) {
      count++;
    }
  }

  if (count == rank.length()) {
    for (int i = 0; i < rank.length(); i++) {
      prob(i) = 1.0/rank.length();
    }
  } else {
    for (int i = 0; i < rank.length(); i++) {
      if (rank(i) == 1) {
        prob(i) = ptarget/count;
      } else {
        prob(i) = (1.0 - ptarget)/(rank.length() - count);
      }
    }
  }

  return prob;

}

// [[Rcpp::export]]
IntegerVector psrandCpp(const IntegerMatrix x, const int ni, const int nj,
                        const int narm, const double ptarget,
                        const int maxdiff, const double pmaxdiff) {

  IntegerVector imbv(narm);
  IntegerVector arm(ni);
  IntegerVector avec = seq(0, narm - 1);
  NumericVector prob(narm, 1.0/narm);
  IntegerVector ndiff;

  arm(0) = as<double>(sample(avec, 1, true, prob));

  // loop for allocation i: pat 1 -> ni
  for (int i = 1; i < ni; i++) {
    for (int j = 0; j < narm; j++) {
      arm(i) = j;
      imbv(j) = imbrange(x, i, nj, narm, arm);
    }
    if (maxdiff == 0) {
      prob = pk(imbv, ptarget);
    } else {
      ndiff = cmdiff(i, narm, arm);
      if (ndiff(0) >= maxdiff) {
        IntegerVector min_arms = ndiff[seq(1, ndiff.length() - 1)];
        prob = pm(narm, min_arms, pmaxdiff);
      } else {
        prob = pk(imbv, ptarget);
      }
    }
    //Rcpp::print(ndiff);
    //Rcpp::print(prob);
    arm(i) = as<double>(sample(avec, 1, true, prob));
  }

  return arm;

}
