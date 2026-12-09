#include <RcppEigen.h>

// [[Rcpp::depends(RcppEigen)]]

using namespace Eigen;
using namespace Rcpp;

//' Random Walk with Restart using Eigen Sparse Matrix
//'
//' @param A column-normalized sparse matrix
//' @param v initial restart vector
//' @param restart restart probability (e.g., 0.5)
//' @param threshold convergence threshold
//' @param max_iter maximal number of iterations
//' @return list containing stationary probabilities and iterations
//' @noRd
// [[Rcpp::export]]
Rcpp::List rwr_eigen_cpp(const Eigen::Map<Eigen::SparseMatrix<double>>& A,
                            const Eigen::Map<Eigen::VectorXd>& v, 
                            double restart, 
                            double threshold, 
                            int max_iter) {
    // The R layer validates these too, but this entry point is reachable
    // directly through Rcpp: restart outside [0,1] gives negative or
    // non-converging scores, threshold <= 0 never converges, and max_iter = 0
    // returns the un-diffused restart vector.
    if (!(restart >= 0.0 && restart <= 1.0)) {
        Rcpp::stop("`restart` must be a single number in [0, 1].");
    }
    if (!(threshold > 0.0)) {
        Rcpp::stop("`threshold` must be a positive number.");
    }
    if (max_iter < 1) {
        Rcpp::stop("`max_iter` must be at least 1.");
    }

    int n = A.rows();
    VectorXd u = v;
    VectorXd u_old = VectorXd::Zero(n);
    
    // Pre-calculate matrices and vectors for iteration
    SparseMatrix<double> trans_A = A * (1.0 - restart);
    VectorXd restart_v = v * restart;
    
    int iter = 0;
    while(iter < max_iter) {
        u_old = u;
        // Sparse matrix multiplication, Eigen optimizes this in C++
        u = trans_A * u_old + restart_v; 
        
        // Check for convergence (L1 norm of difference)
        if((u - u_old).cwiseAbs().sum() < threshold) {
            iter++;
            break;
        }
        iter++;
    }
    
    return Rcpp::List::create(
        Rcpp::Named("score") = Rcpp::wrap(u),
        Rcpp::Named("iterations") = iter
    );
}
