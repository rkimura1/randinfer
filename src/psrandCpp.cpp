#include <Rcpp.h>
#include <Rmath.h>

using namespace Rcpp;

int imbrange(const IntegerMatrix x, const int ni, const int nj, const int narm, const IntegerVector arm) {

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
  // Rcout << \"rank: \" << rank << \", prob: \" << prob << \"\\n\";

  return prob;

}

// [[Rcpp::export]]
IntegerVector psrandCpp(const IntegerMatrix x, const int ni, const int nj, const int narm, const double ptarget) {

  IntegerVector imbv(narm);
  IntegerVector arm(ni);
  IntegerVector avec = seq(0, narm - 1);
  NumericVector prob(narm, 1.0/narm);

  arm(0) = as<double>(sample(avec, 1, true, prob));

  // loop for allocation i: pat 1 -> ni
  for (int i = 1; i < ni; i++) {
    for (int j = 0; j < narm; j++) {
      arm(i) = j;
      imbv(j) = imbrange(x, i, nj, narm, arm);
    }
    prob = pk(imbv, ptarget);
    // Rcout << \"imbv: \" << imbv << \"\\n\";
    arm(i) = as<double>(sample(avec, 1, true, prob));
  }

  return arm;

}
