#include <Rcpp.h>
#include <algorithm> // For std::upper_bound

using namespace Rcpp;

// 8-point Gauss-Legendre nodes and weights on [-1,1]
static const double nodes[8] = {
  -0.9602898564975363, -0.7966664774136267,
  -0.5255324099163290, -0.1834346424956498,
  0.1834346424956498,  0.5255324099163290,
  0.7966664774136267,  0.9602898564975363
};

static const double weights[8] = {
  0.1012285362903763, 0.2223810344533745,
  0.3137066458778873, 0.3626837833783620,
  0.3626837833783620, 0.3137066458778873,
  0.2223810344533745, 0.1012285362903763
};

// G(p,a) = (p^(a+1) + (1-p)^(a+1) - 1) / (2 a (a+1))
inline double G_fun(double p, double a) {
  double pa1 = std::pow(p, a + 1.0);
  double qa1 = std::pow(1.0 - p, a + 1.0);
  return (pa1 + qa1 - 1.0) / (2.0 * a * (a + 1.0));
}

// g(p,a)
inline double g_fun(double p, double a) {
  double pa = std::pow(p, a);
  double qa = std::pow(1.0 - p, a);
  return (pa - qa) / (2.0 * a);
}

// [[Rcpp::export]]
double crps_alpha(NumericVector grid,
                  NumericVector Fgrid,
                  double a,
                  NumericVector yvec) {
  
  if (a == 0.0 || a == -1.0)
    stop("a must be different from 0 and -1");
  
  int n = grid.size();
  int m = yvec.size();
  double total = 0.0;
  
  for (int j = 0; j < m; j++) {
    
    double y = yvec[j];
    
    // Find interval containing y using binary search (O(log n))
    if (y < grid[0] || y > grid[n - 1]) {
      stop("Some y is outside the grid range");
    }
    
    auto it = std::upper_bound(grid.begin(), grid.end(), y);
    int idx = std::distance(grid.begin(), it) - 1;
    if (idx < 0) idx = 0;             
    if (idx >= n - 1) idx = n - 2;    
    
    double S = 0.0;
    
    // LEFT PART: ∫ [G(F,a) - g(F,a) F]
    for (int i = 0; i < idx; i++) {
      double a_x = grid[i];
      double b_x = grid[i+1];
      double Fa  = Fgrid[i];
      double Fb  = Fgrid[i+1];
      
      double half = 0.5 * (b_x - a_x);
      
      if (half > 0.0) {
        for (int k = 0; k < 8; k++) {
          double t = 0.5 * (1.0 + nodes[k]);
          double Fx = Fa + t * (Fb - Fa);
          
          double Gv = G_fun(Fx, a);
          double gv = g_fun(Fx, a);
          
          double integrand = Gv - gv * Fx;
          S += weights[k] * integrand * half;
        }
      }
    }
    
    // Interval containing y (left part)
    {
      double a_x = grid[idx];
      double b_x = y;
      double Fa  = Fgrid[idx];
      double Fb_full = Fgrid[idx+1];
      
      // Prevent division by zero if grid points are identical
      double grid_diff = grid[idx+1] - a_x;
      double Fb = (grid_diff > 0.0) ? (Fa + (Fb_full - Fa) * ((y - a_x) / grid_diff)) : Fa;
      
      double half = 0.5 * (b_x - a_x);
      
      if (half > 0.0) {
        for (int k = 0; k < 8; k++) {
          double t = 0.5 * (1.0 + nodes[k]);
          double Fx = Fa + t * (Fb - Fa);
          
          double Gv = G_fun(Fx, a);
          double gv = g_fun(Fx, a);
          
          double integrand = Gv - gv * Fx;
          S += weights[k] * integrand * half;
        }
      }
    }
    
    // RIGHT PART: ∫ [G(F,a) + g(F,a)(1-F)]
    {
      double a_x = y;
      double b_x = grid[idx+1];
      double Fa_full = Fgrid[idx];
      double Fb_full = Fgrid[idx+1];
      
      double grid_diff = grid[idx+1] - grid[idx];
      double Fa = (grid_diff > 0.0) ? (Fa_full + (Fb_full - Fa_full) * ((y - grid[idx]) / grid_diff)) : Fa_full;
      double Fb = Fb_full;
      
      double half = 0.5 * (b_x - a_x);
      
      if (half > 0.0) {
        for (int k = 0; k < 8; k++) {
          double t = 0.5 * (1.0 + nodes[k]);
          double Fx = Fa + t * (Fb - Fa);
          
          double Gv = G_fun(Fx, a);
          double gv = g_fun(Fx, a);
          
          double integrand = Gv + gv * (1.0 - Fx);
          S += weights[k] * integrand * half;
        }
      }
    }
    
    // Remaining right intervals
    for (int i = idx + 1; i < n - 1; i++) {
      double a_x = grid[i];
      double b_x = grid[i+1];
      double Fa  = Fgrid[i];
      double Fb  = Fgrid[i+1];
      
      double half = 0.5 * (b_x - a_x);
      
      if (half > 0.0) {
        for (int k = 0; k < 8; k++) {
          double t = 0.5 * (1.0 + nodes[k]);
          double Fx = Fa + t * (Fb - Fa);
          
          double Gv = G_fun(Fx, a);
          double gv = g_fun(Fx, a);
          
          double integrand = Gv + gv * (1.0 - Fx);
          S += weights[k] * integrand * half;
        }
      }
    }
    
    total += S;
  }
  
  return total / m;
}