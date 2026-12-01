/** Include **/
#include <Rcpp.h>
#include <RcppEigen.h>
using namespace Rcpp;

#include <random> // for generating samples from standard normal distribution
#include <memory>
#include <numeric>


#ifdef _OPENMP
  #include <omp.h>
#endif


#include "aceDLNMcppadClass.hpp"
#include "aceDLNMeigenClass.hpp"

// #include <LBFGSB.h>
// using namespace LBFGSpp;
// TODO: use https://github.com/yixuan/LBFGSpp


std::vector<Mat> convertListToVectorMat(List rList) {

  int n = rList.size();

  std::vector<Mat> matrixVector;


  for (int i = 0; i < n; ++i) {
    NumericMatrix rMatrix = as<NumericMatrix>(rList[i]);
    Eigen::Map<Eigen::MatrixXd> eigenMatrix(as<Eigen::Map<Eigen::MatrixXd>>(rMatrix));
    matrixVector.push_back(eigenMatrix.cast<Scalar>());
  }

  return matrixVector;
}

std::vector<Eigen::MatrixXd> convertListToVectorEigenMatrixXd(List rList) {

  int n = rList.size();

  std::vector<Eigen::MatrixXd> matrixVector;


  for (int i = 0; i < n; ++i) {
    NumericMatrix rMatrix = as<NumericMatrix>(rList[i]);
    Eigen::Map<Eigen::MatrixXd> eigenMatrix(as<Eigen::Map<Eigen::MatrixXd>>(rMatrix));
    matrixVector.push_back(eigenMatrix);
  }

  return matrixVector;
}

std::vector<Eigen::VectorXd> convertListToVectorEigenVectorXd(List rList) {

  int n = rList.size();
  std::vector<Eigen::VectorXd> vectorList;

  for (int i = 0; i < n; ++i) {
    NumericVector rVector = as<NumericVector>(rList[i]);
    Eigen::Map<Eigen::VectorXd> eigenVector(as<Eigen::Map<Eigen::VectorXd>>(rVector));
    vectorList.push_back(eigenVector);
  }

  return vectorList;
}


std::vector<Vec> convertListToVectorVec(List rList) {

  int n = rList.size();
  std::vector<Vec> vectorList;

  for (int i = 0; i < n; ++i) {
    NumericVector rVector = as<NumericVector>(rList[i]);
    Eigen::Map<Eigen::VectorXd> eigenVector(as<Eigen::Map<Eigen::VectorXd>>(rVector));
    vectorList.push_back(eigenVector.cast<Scalar>());
  }

  return vectorList;
}


struct LAMLResult {
    double fn;
    Eigen::VectorXd gradient;
};


CppAD::ADFun<double> LAMLTape(Model& modelobj, Modelcppad& modelcppadobj){
    // if(!modelcppadobj.ifhastape) {
      int kE = modelobj.kE;
      int kw = modelobj.kw;
      int kwopt = modelobj.kwopt;
      int kbetaR = modelobj.kbetaR;
      int kbetaF = modelobj.kbetaF;
      int p = modelobj.p;
      int M = modelobj.M;

      Eigen::VectorXd R_alpha_f = modelobj.alpha_f;
      Eigen::VectorXd R_betaR = modelobj.betaR;
      Eigen::VectorXd R_betaF = modelobj.betaF;
      Eigen::VectorXd R_phi = modelobj.phi;

      double R_log_theta = modelobj.log_theta;
      Eigen::VectorXd R_log_smoothing_f = modelobj.log_smoothing_f;
      Eigen::VectorXd R_log_smoothing_w = modelobj.log_smoothing_w;
      Eigen::VectorXd R_logsmoothing = modelobj.logsmoothing;

      Vec alpha_f = R_alpha_f.cast<Scalar>();
      Vec betaR = R_betaR.cast<Scalar>();
      Vec betaF = R_betaF.cast<Scalar>();
      Vec phi = R_phi.cast<Scalar>();

      Scalar log_theta = R_log_theta;
      Vec log_smoothing_f = R_log_smoothing_f.cast<Scalar>();
      Vec log_smoothing_w = R_log_smoothing_w.cast<Scalar>();
      Vec logsmoothing = R_logsmoothing.cast<Scalar>();

      // alpha_f, phi, betaR, betaF, log_theta, log_smoothing_f, log_smoothing_w, logsmoothing


      Vec at(kE+kbetaR+kbetaF + kwopt + 1+2*M + p);
      at << alpha_f, phi, betaR, betaF, log_theta, log_smoothing_f, log_smoothing_w, logsmoothing;


      // start reverse mode
      Vec result(1);
      CppAD::ADFun<double> gr;

      CppAD::Independent(at);
      modelcppadobj.setAlphaF(at.segment(0, kE));
      modelcppadobj.setPhi(at.segment(kE, kwopt));
      modelcppadobj.setBetaR(at.segment(kE+kwopt, kbetaR));
      modelcppadobj.setBetaF(at.segment(kE+kwopt+kbetaR, kbetaF));
      modelcppadobj.setLogTheta(at(kE+kbetaR+kbetaF+kwopt));
      modelcppadobj.setLogSmoothingF(at.segment(kE+kbetaR+kbetaF+kwopt+1, M));
      modelcppadobj.setLogSmoothingW(at.segment(kE+kbetaR+kbetaF+kwopt+1+M, M));
      modelcppadobj.setLogsmoothing(at.segment(kE+kbetaR+kbetaF+kwopt+1+2*M, p));


      modelcppadobj.derivative_coef();
      modelcppadobj.derivative_he();
      result(0) = modelcppadobj.logdetH05();

      gr.Dependent(at, result);
      // gr.optimize();
      // modelcppadobj.gr = gr;
      return gr;
      // END reverse



      // Forward mode 1
      // std::vector<Scalar> at_std(at.data(), at.data() + (kE+kbetaR+kbetaF + kw-1 + 3 + p));

      // CppAD::Independent(at_std);

      // std::vector<Scalar> result(1);
      // Vec at_eigen = Eigen::Map<Vec>(at_std.data(), (kE+kbetaR+kbetaF + kw-1 + 3 + p));
      // modelcppadobj.setAlphaF(at_eigen.segment(0, kE));
      // modelcppadobj.setPhi(at_eigen.segment(kE, kw-1));
      // modelcppadobj.setBetaR(at_eigen.segment(kE+kw-1, kbetaR));
      // modelcppadobj.setBetaF(at_eigen.segment(kE+kw-1+kbetaR, kbetaF));
      // modelcppadobj.setLogTheta(at_eigen(kE+kbetaR+kbetaF+kw-1));
      // modelcppadobj.setLogSmoothingF(at_eigen(kE+kbetaR+kbetaF+kw-1+1));
      // modelcppadobj.setLogSmoothingW(at_eigen(kE+kbetaR+kbetaF+kw-1+2));
      // modelcppadobj.setLogsmoothing(at_eigen.segment(kE+kbetaR+kbetaF+kw-1+3, p));

      // modelcppadobj.derivative_coef();
      // modelcppadobj.derivative_he();
      // result[0] = modelcppadobj.logdetH05();

      // CppAD::ADFun<double> gr(at_std, result);
      // END forward 1


      // Forward mode 2
      // CppAD::Independent(at);

      // Vec result(1);
      // modelcppadobj.setAlphaF(at.segment(0, kE));
      // modelcppadobj.setPhi(at.segment(kE, kw-1));
      // modelcppadobj.setBetaR(at.segment(kE+kw-1, kbetaR));
      // modelcppadobj.setBetaF(at.segment(kE+kw-1+kbetaR, kbetaF));
      // modelcppadobj.setLogTheta(at(kE+kbetaR+kbetaF+kw-1));
      // modelcppadobj.setLogSmoothingF(at(kE+kbetaR+kbetaF+kw-1+1));
      // modelcppadobj.setLogSmoothingW(at(kE+kbetaR+kbetaF+kw-1+2));
      // modelcppadobj.setLogsmoothing(at.segment(kE+kbetaR+kbetaF+kw-1+3, p));


      // modelcppadobj.derivative_coef();
      // modelcppadobj.derivative_he();
      // result(0) = modelcppadobj.logdetH05();

      // CppAD::ADFun<double> gr(at, result);
      // END forward 2


      // modelcppadobj.ifhastape = true;





    // }
}

LAMLResult LAML(Model& modelobj, Modelcppad& modelcppadobj) {
    LAMLResult result;
    double u_LAML;
    int kE = modelobj.kE;
    int kw = modelobj.kw;
    int kwopt = modelobj.kwopt;
    int kbetaR = modelobj.kbetaR;
    int kbetaF = modelobj.kbetaF;
    int p = modelobj.p;
    int M = modelobj.M;

    modelobj.derivative_coef();
    modelobj.derivative_he();
    modelobj.derivative_full();
    modelobj.NegativeLogLikelihood();

    Eigen::VectorXd alpha_f = modelobj.alpha_f;
    Eigen::VectorXd phi = modelobj.phi;
    Eigen::VectorXd betaR = modelobj.betaR;
    Eigen::VectorXd betaF = modelobj.betaF;

    Eigen::VectorXd gr_s_u_vec = modelobj.gr_s_u_vec;
    Eigen::VectorXd gr_s_par_vec = modelobj.gr_s_par_vec;
    Eigen::MatrixXd he_s_u_mat = modelobj.he_s_u_mat;
    Eigen::MatrixXd he_s_par_u_mat = modelobj.he_s_par_u_mat;


    double log_theta = modelobj.log_theta;
    Eigen::VectorXd log_smoothing_f = modelobj.log_smoothing_f;
    Eigen::VectorXd log_smoothing_w = modelobj.log_smoothing_w;
    Eigen::VectorXd logsmoothing = modelobj.logsmoothing;

    // First derivative of LAML

    CppAD::ADFun<double> cppadgr = LAMLTape(modelobj, modelcppadobj);



    Eigen::VectorXd at0(kE+kbetaR+kbetaF + kwopt + 1 + 2*M + p);
    at0 << alpha_f, phi, betaR, betaF, log_theta, log_smoothing_f, log_smoothing_w, logsmoothing;

    // // reverse mode
    // Eigen::VectorXd g_LAML(kE + kwopt + 1 + 2*M + kbetaR+kbetaF + p);
    // g_LAML.setZero();
    // g_LAML = cppadgr.Jacobian(at0);
    // // END reverse mode

    // using reverse mode Reverse(1).
    // Should be faster than Jacobian when dim(output) is 1.
    std::vector<double> x(at0.data(), at0.data() + at0.size());
    // 1) Evaluate f at x (zero-order forward)
    cppadgr.Forward(0, x);
    // 2) Seed the single output with 1.0 (since output is scalar)
    std::vector<double> w(1, 1.0);
    // 3) One reverse sweep gives the whole gradient
    std::vector<double> grad = cppadgr.Reverse(1, w);
    // 4) Map to Eigen
    Eigen::Map<const Eigen::VectorXd> g_LAML_map(grad.data(), static_cast<Eigen::Index>(grad.size()));
    Eigen::VectorXd g_LAML = g_LAML_map;
    // END using reverse mode Reverse(1)


    // forward mode 1, 2
    // std::vector<Scalar> at0_std(at0.data(), at0.data() + (kE+kbetaR+kbetaF + kw-1 + 3 + p));
    // std::vector<double> dx((kE+kbetaR+kbetaF + kw-1 + 3 + p), 0.0);
    // std::vector<double> g_LAML_std((kE+kbetaR+kbetaF + kw-1 + 3 + p));
    //  std::vector<double> dy(1);
    // for (size_t i = 0; i < (kE+kbetaR+kbetaF + kw-1 + 3 + p); ++i) {
    //     dx[i] = 1.0;
    //     dy = modelcppadobj.gr.Forward(1, dx);
    //     g_LAML_std[i] = dy[0];
    //     dx[i] = 0.0;
    // }

    // Eigen::VectorXd g_LAML = Eigen::Map<Eigen::VectorXd>(g_LAML_std.data(), g_LAML_std.size());
    // END forward mode 1, 2




    u_LAML = modelobj.logdetH05() + modelobj.NegLogL - modelobj.n/2.0 * log(2*3.141592653589793238462643383279);


    // In R: grad[-(1:(kE+kw-1))] - H.full[-(1:(kE+kw-1)),(1:(kE+kw-1))] %*% as.vector(solve(H.alpha, grad[(1:(kE+kw-1))]))
    Eigen::VectorXd g1 = g_LAML.segment(0, kE+kwopt+kbetaR+kbetaF) + gr_s_u_vec;
    Eigen::VectorXd g2 = g_LAML.segment(kE+kwopt+kbetaR+kbetaF, 1+2*M+p) + gr_s_par_vec;
    Eigen::VectorXd gr = g2 - he_s_par_u_mat * he_s_u_mat.ldlt().solve(g1);

    result.fn = u_LAML;
    result.gradient = gr;
    return result;
}




// [[Rcpp::export]]
List aceDLNMadditivebuild(const Eigen::VectorXd R_y,
                   const List R_B_inner_list,
                   const List R_knots_f_list, //  const Eigen::VectorXd R_knots_f,
                   const Eigen::MatrixXd R_Sw_large,
                   const List R_Sf_list, //const Eigen::MatrixXd R_Sf,
                   const Eigen::MatrixXd R_Dw,
                   const Eigen::MatrixXd R_Xrand,
                   const Eigen::MatrixXd R_Xfix,
                   const List R_Zf_list, // const Eigen::MatrixXd R_Zf,
                   const Eigen::VectorXd R_Xoffset,
                   const Eigen::VectorXd R_r,
                   const Eigen::MatrixXd R_K,
                   const Eigen::VectorXd R_a,
                   Eigen::VectorXd R_alpha_f,
                   Eigen::VectorXd R_phi,
                   double R_log_theta,
                   Eigen::VectorXd R_log_smoothing_f,
                   Eigen::VectorXd R_log_smoothing_w,
                   Eigen::VectorXd R_betaR,
                   Eigen::VectorXd R_betaF,
                   Eigen::VectorXd R_logsmoothing,
                   bool gaussian = false) {
    // convert
    Vec y = R_y.cast<Scalar>();
    std::vector<Mat> B_inner_list = convertListToVectorMat(R_B_inner_list);
    std::vector<Eigen::MatrixXd> R_B_inner_Eigen_list = convertListToVectorEigenMatrixXd(R_B_inner_list);

    // Vec knots_f = R_knots_f.cast<Scalar>();
    std::vector<Vec> knots_f_list = convertListToVectorVec(R_knots_f_list);
    std::vector<Eigen::VectorXd> R_knots_f_Eigen_list = convertListToVectorEigenVectorXd(R_knots_f_list);
    Mat Sw_large = R_Sw_large.cast<Scalar>();
    // Mat Sf = R_Sf.cast<Scalar>();
    std::vector<Mat> Sf_list = convertListToVectorMat(R_Sf_list);
    std::vector<Eigen::MatrixXd> R_Sf_Eigen_list = convertListToVectorEigenMatrixXd(R_Sf_list);
    Mat Dw = R_Dw.cast<Scalar>();
    Mat Xrand = R_Xrand.cast<Scalar>();
    Mat Xfix = R_Xfix.cast<Scalar>();
    // Mat Zf = R_Zf.cast<Scalar>();
    std::vector<Mat> Zf_list = convertListToVectorMat(R_Zf_list);
    std::vector<Eigen::MatrixXd> R_Zf_Eigen_list = convertListToVectorEigenMatrixXd(R_Zf_list);
    Vec Xoffset = R_Xoffset.cast<Scalar>();
    Vec r = R_r.cast<Scalar>();
    Mat K = R_K.cast<Scalar>();
    Vec a = R_a.cast<Scalar>();
    Vec alpha_f = R_alpha_f.cast<Scalar>();
    Vec phi = R_phi.cast<Scalar>();
    Scalar log_theta = R_log_theta;
    Vec log_smoothing_f = R_log_smoothing_f.cast<Scalar>();
    Vec log_smoothing_w = R_log_smoothing_w.cast<Scalar>();
    Vec betaR = R_betaR.cast<Scalar>();
    Vec betaF = R_betaF.cast<Scalar>();
    Vec logsmoothing = R_logsmoothing.cast<Scalar>();


    Modelcppad* modelcppadobj_ptr = new Modelcppad(y, B_inner_list, knots_f_list, Sw_large, Sf_list, Dw,
                                                   Xrand, Xfix, Zf_list, Xoffset, r, K, a,
                                                   alpha_f, phi, log_theta, log_smoothing_f, log_smoothing_w,
                                                   betaR, betaF, logsmoothing, gaussian);

    Rcpp::XPtr<Modelcppad> ptrcppad(modelcppadobj_ptr);

    Model* modelobj_ptr = new Model(R_y, R_B_inner_Eigen_list, R_knots_f_Eigen_list, R_Sw_large, R_Sf_Eigen_list, R_Dw,
                                    R_Xrand, R_Xfix, R_Zf_Eigen_list, R_Xoffset, R_r, R_K, R_a,
                                    R_alpha_f, R_phi, R_log_theta, R_log_smoothing_f, R_log_smoothing_w,
                                    R_betaR, R_betaF, R_logsmoothing, gaussian);
    Rcpp::XPtr<Model> ptr(modelobj_ptr);


    return List::create(Named("address.eigen") = ptr,
                        Named("address.cppad") = ptrcppad);
}






// [[Rcpp::export]]
List aceDLNMadditiveopt(SEXP ptr,
                SEXP ptrcppad,
                Eigen::VectorXd R_alpha_f,
                Eigen::VectorXd R_phi,
                double R_log_theta,
                Eigen::VectorXd R_log_smoothing_f,
                Eigen::VectorXd R_log_smoothing_w,
                Eigen::VectorXd R_betaR,
                Eigen::VectorXd R_betaF,
                Eigen::VectorXd R_logsmoothing,
                bool verbose) {


    Rcpp::XPtr<Model> modelobj_ptr(ptr);
    Rcpp::XPtr<Modelcppad> modelcppadobj_ptr(ptrcppad);

    Model& modelobj = *modelobj_ptr;
    Modelcppad& modelcppadobj = *modelcppadobj_ptr;

    modelobj.setAlphaF(R_alpha_f);
    modelobj.setPhi(R_phi);
    modelobj.setBetaR(R_betaR);
    modelobj.setBetaF(R_betaF);
    modelobj.setLogTheta(R_log_theta);
    modelobj.setLogSmoothingF(R_log_smoothing_f);
    modelobj.setLogSmoothingW(R_log_smoothing_w);
    modelobj.setLogsmoothing(R_logsmoothing);



    // Vec alpha_f = R_alpha_f.cast<Scalar>();
    // Vec phi = R_phi.cast<Scalar>();
    // Scalar log_theta = R_log_theta;
    // Scalar log_smoothing_f = R_log_smoothing_f;
    // Scalar log_smoothing_w = R_log_smoothing_w;
    // Vec betaR = R_betaR.cast<Scalar>();
    // Vec betaF = R_betaF.cast<Scalar>();
    // Vec logsmoothing = R_logsmoothing.cast<Scalar>();

    // modelobj.setAlphaF(alpha_f);
    // modelobj.setPhi(phi);
    // modelobj.setBetaR(betaR);
    // modelobj.setBetaF(betaF);
    // modelobj.setLogTheta(log_theta);
    // modelobj.setLogSmoothingF(log_smoothing_f);
    // modelobj.setLogSmoothingW(log_smoothing_w);
    // modelobj.setLogsmoothing(logsmoothing);

    // Inner opt
    Inner(modelobj, verbose);
    // PL(modelobj, verbose);
    // get gr of LAML
    LAMLResult LAMLresult;
    LAMLresult = LAML(modelobj, modelcppadobj); // comment out for debug


    // if(hasNaN(LAMLresult.gradient)) {
    //   // rebuild the tape
    //   modelcppadobj.ifhastape = false;
    //   LAMLresult = LAML(modelobj, modelcppadobj);
    // }
    return List::create(Named("LAML.fn") = LAMLresult.fn,
                        Named("LAML.gradient") = LAMLresult.gradient,
                        Named("alpha_f.mod") = modelobj.alpha_f,
                        Named("phi.mod") = modelobj.phi,
                        Named("betaR.mod") = modelobj.betaR,
                        Named("betaF.mod") = modelobj.betaF,
                        Named("address") = modelobj_ptr
                        );
}




// [[Rcpp::export]]
List aceDLNMadditiveCI(SEXP ptr,
               const int Rci,
               const int rseed,
               bool ifeta,
               bool delta,
               bool verbose,
               Rcpp::Nullable<Rcpp::NumericMatrix> R_he_input = R_NilValue) {

  Rcpp::XPtr<Model> modelobj_ptr(ptr);
  Model& modelobj = *modelobj_ptr;


  Eigen::VectorXd R_alpha_f = modelobj.alpha_f;
  Eigen::VectorXd R_phi = modelobj.phi;
  Eigen::VectorXd R_betaR = modelobj.betaR;
  Eigen::VectorXd R_betaF = modelobj.betaF;

  Eigen::MatrixXd R_Dw = modelobj.Dw;
  Eigen::MatrixXd R_K = modelobj.K;
  Eigen::VectorXd R_a = modelobj.a;

  int kw = modelobj.kw;
  int kwopt = modelobj.kwopt;
  int kE = modelobj.kE;
  int kbetaR = modelobj.kbetaR;
  int kbetaF = modelobj.kbetaF;
  int M = modelobj.M;
  int kwp = modelobj.kwp;
  int kEp = modelobj.kEp;

  int paraSize = kE+kwopt+kbetaR+kbetaF;
  int paraSizefull;

  // hessian
  Eigen::MatrixXd R_he;
  Eigen::VectorXd R_alpha_w(kw);

  // Vectors for sampling
  Eigen::VectorXd R_phi_sample(kwopt);
  Eigen::VectorXd R_phiKa_sample(kw-1);
  Eigen::VectorXd R_alpha_w_sample(kw);
  Eigen::VectorXd R_alpha_f_sample(kE);
  Eigen::VectorXd R_betaR_sample(kbetaR);
  Eigen::VectorXd R_betaF_sample(kbetaF);

  // Matrices to save results
  Eigen::MatrixXd phi_sample_mat(Rci, kwopt);
  Eigen::MatrixXd alpha_w_sample_mat(Rci, kw);
  Eigen::MatrixXd alpha_f_sample_mat(Rci, kE);
  Eigen::MatrixXd betaR_sample_mat(Rci, kbetaR);
  Eigen::MatrixXd betaF_sample_mat(Rci, kbetaF);

  int n = modelobj.n;

  // components for eta
  Eigen::MatrixXd R_E;
  Eigen::VectorXd eta_sample;
  Eigen::MatrixXd eta_sample_mat;

  Eigen::VectorXd eta_E_sample;
  Eigen::VectorXd eta_other_sample;
  Eigen::MatrixXd eta_E_sample_mat;
  Eigen::MatrixXd eta_other_sample_mat;

  std::vector<Eigen::MatrixXd> R_B_inner_list = modelobj.getB_inner_list();
  std::vector<Eigen::VectorXd>  R_knots_f_list = modelobj.getknots_f_list();
  std::vector<Eigen::MatrixXd> R_Zf_list = modelobj.getZf_list();
  Eigen::MatrixXd R_Xfix = modelobj.getXfix();
  Eigen::MatrixXd R_Xrand = modelobj.getXrand();
  Eigen::VectorXd R_Xoffset = modelobj.getXoffset();
  Eigen::VectorXd R_Bf(kE);

  if(ifeta) {
    R_E.resize(n, M);
    eta_sample.resize(n);
    eta_sample_mat.resize(Rci, n);
    eta_E_sample.resize(n);
    eta_other_sample.resize(n);
    eta_E_sample_mat.resize(Rci, n);
    eta_other_sample_mat.resize(Rci, n);
  }

  // Mode of phi
  Eigen::VectorXd R_phi_mod = R_phi;
  // Generate phi
  double R_alpha_w_C_denominator;
  Eigen::VectorXd R_phi_long(kw);
  Eigen::VectorXd R_phiKa = R_K * R_phi + R_a;


  paraSizefull = paraSize;

  // Joint
  // R_he = modelobj.he_s_u_mat;
  if (R_he_input.isNotNull()) {
    R_he = Rcpp::as<Eigen::MatrixXd>(R_he_input.get());
  } else {
    R_he = modelobj.he_s_u_mat;
  }
  Eigen::VectorXd R_u_mod(paraSizefull);
  // Hessian
  // cholesky of inverse Hessian
  Eigen::MatrixXd R_he_u_L(paraSize, paraSize);
  Eigen::MatrixXd R_he_u_L_inv(paraSizefull, paraSize);
  Eigen::VectorXd zjoint(paraSize);
  Eigen::VectorXd samplejoint(paraSizefull);


  R_u_mod << R_alpha_f, R_phi, R_betaR, R_betaF;

  // cholesky of inverse Hessian
  R_he_u_L = R_he.llt().matrixL();

  R_he_u_L_inv = (invertL(R_he_u_L)).transpose();

  // std::random_device rd;
  // std::mt19937 gen(rd());
  std::mt19937 gen(rseed);
  std::normal_distribution<> dist(0, 1);


  for(int i = 0; i < Rci; i++)
  {
    // Jointly sample
    for (int j = 0; j < paraSize; j++) {
      zjoint(j) = dist(gen);
    }
    samplejoint = R_u_mod + R_he_u_L_inv * zjoint;
    // get alpha_f
    R_alpha_f_sample = samplejoint.segment(0, kE);


    // get phi
    R_phi_sample = samplejoint.segment(kE, kwopt);
    R_phiKa_sample = R_K * R_phi_sample + R_a;

    // get alpha_w
    // for (int j = 0; j < (kw - 1); j++) {
    //   R_phi_long(j + 1) = R_phiKa_sample(j);
    // }
    // R_alpha_w_C_denominator = sqrt(R_phi_long.dot(R_Dw * R_phi_long));
    // R_alpha_w_sample = R_phi_long / R_alpha_w_C_denominator;

    for (int j = 0; j < M; j++) {
      R_phi_long(j*kwp) = 1.0;
      R_phi_long.segment(j*kwp + 1, kwp-1) = R_phiKa_sample.segment(j*(kwp-1), (kwp-1));
    }
    for (int j = 0; j < M; j++) {
      R_alpha_w_C_denominator = sqrt(R_phi_long.segment(j*kwp, kwp).dot(R_Dw * R_phi_long.segment(j*kwp, kwp)));
      R_alpha_w_sample.segment(j*kwp, kwp) = R_phi_long.segment(j*kwp, kwp) / R_alpha_w_C_denominator;
    }

    // get betaR
    R_betaR_sample = samplejoint.segment(kE+kwopt, kbetaR);
    // get betaF
    R_betaF_sample = samplejoint.segment(kE+kwopt+kbetaR, kbetaF);

    // save
    phi_sample_mat.row(i) = R_phi_sample.transpose();


    if(ifeta) {
      for (int j = 0; j < M; j++) {
        R_E.col(j) = R_B_inner_list.at(j) * R_alpha_w_sample.segment(j*kwp, kwp);
      }
      for (int ii = 0; ii < n; ii++) {
        for (int j = 0; j < M; j++) {
          R_Bf.segment(j*kEp, kEp) = BsplinevecCon(R_E(ii,j), R_knots_f_list.at(j), 4, R_Zf_list.at(j));
        }
        eta_E_sample(ii) = R_Bf.dot(R_alpha_f_sample);
        eta_other_sample(ii) = R_Xfix.row(ii).dot(R_betaF_sample) + R_Xrand.row(ii).dot(R_betaR_sample);
        eta_sample(ii) = eta_E_sample(ii) + eta_other_sample(ii) + R_Xoffset(ii);
      }

      eta_E_sample = eta_E_sample + eta_other_sample.mean()*Eigen::VectorXd::Ones(n);
      eta_other_sample = eta_other_sample - eta_other_sample.mean()*Eigen::VectorXd::Ones(n);

      eta_E_sample_mat.row(i) = eta_E_sample.transpose();
      eta_other_sample_mat.row(i) = eta_other_sample.transpose();

      eta_sample_mat.row(i) = eta_sample.transpose();
    }

    // save
    alpha_w_sample_mat.row(i) = R_alpha_w_sample.transpose();
    alpha_f_sample_mat.row(i) = R_alpha_f_sample.transpose();
    betaR_sample_mat.row(i) = R_betaR_sample.transpose();
    betaF_sample_mat.row(i) = R_betaF_sample.transpose();
  }

  return List::create(Named("phi_sample") = phi_sample_mat,
                    Named("alpha_w_sample") = alpha_w_sample_mat,
                    Named("alpha_f_sample") = alpha_f_sample_mat,
                    Named("betaR_sample") = betaR_sample_mat,
                    Named("betaF_sample") = betaF_sample_mat,
                    Named("eta_sample_mat") = eta_sample_mat,
                    Named("eta_E_sample_mat") = eta_E_sample_mat,
                    Named("eta_other_sample_mat") = eta_other_sample_mat,
                    Named("Hessian_inner") = R_he);

}



// [[Rcpp::export]]
List ConditionalAICaceDLNMadditive(SEXP ptr) {

  Rcpp::XPtr<Model> modelobj_ptr(ptr);
  Model& modelobj = *modelobj_ptr;

  modelobj.prepare_AIC();
  
  Eigen::MatrixXd R_I;
  R_I = modelobj.I_mat;

  Eigen::MatrixXd IS_mat = modelobj.IS_mat;

  Eigen::MatrixXd Vbeta = IS_mat.ldlt().solve(Eigen::MatrixXd::Identity(IS_mat.rows(), IS_mat.cols())); // solve(IS_mat)
  Eigen::MatrixXd Khat = modelobj.Khat;
  

  double l = modelobj.NegLogL_l;
 
  // the widely used version of conditional AIC proposed by Hastie and Tibshirani (1990).
  // See Wood et al. 2016 JASA
  Eigen::MatrixXd mat_AIC = Vbeta * R_I;
  // double edf1 = (2 * mat_AIC - mat_AIC * mat_AIC).trace();
  double edf_conventional = mat_AIC.trace();
  double AIC_conventional = 2.0*l + 2.0*edf_conventional;

  // proposed conditional AIC
  Eigen::MatrixXd mat_cAIC = Khat * Vbeta;
  double edf_cAIC = mat_cAIC.trace();
  double AIC_cAIC = 2.0*l + 2.0*edf_cAIC;

  return List::create(Named("l") = -1.0*l,
                        Named("edf_conventional") = edf_conventional,
                        Named("AIC_conventional") = AIC_conventional,
                        Named("edf_cAIC") = edf_cAIC,
                        Named("AIC_cAIC") = AIC_cAIC
                        );
}



// [[Rcpp::export]]
List NCVaceDLNMadditive(SEXP ptr, const List nei_list, bool verbose = false, int nthreads = 1) {
  Rcpp::XPtr<Model> modelobj_ptr(ptr);
  Model& modelobj = *modelobj_ptr;


  int kw = modelobj.kw;
  int kwopt = modelobj.kwopt;
  int kE = modelobj.kE;
  int kbetaR = modelobj.kbetaR;
  int kbetaF = modelobj.kbetaF;
  int M = modelobj.M;
  int kwp = modelobj.kwp;
  int kEp = modelobj.kEp;
  int n = modelobj.n;



  Eigen::VectorXd alpha_f = modelobj.alpha_f;
  Eigen::VectorXd phi = modelobj.phi;
  Eigen::VectorXd betaR = modelobj.betaR;
  Eigen::VectorXd betaF = modelobj.betaF;
  double log_theta = modelobj.log_theta;


  Eigen::VectorXd beta_mod(kE+kbetaR+kbetaF + kwopt + 1);
  beta_mod << alpha_f, phi, betaR, betaF, log_theta;
  Eigen::MatrixXd beta_nei(beta_mod.size(), nei_list.size());

  modelobj.derivative_coef();
  modelobj.derivative_he();
  modelobj.derivative_full();
  modelobj.prepare_AIC(); // for gunpen_nei
  // Eigen::MatrixXd Hpen = modelobj.he_s_u_mat;
  Eigen::MatrixXd Hpen = modelobj.IS_mat;


  Eigen::MatrixXd Kleft = modelobj.Kleft; // dim = (kwopt+kE+kbetaR+kbetaF+1, n)
  // Eigen::VectorXd gnei(Kleft.rows() - 1);
  Eigen::VectorXd gnei(Kleft.rows());
  

  Eigen::VectorXd nei_vec;
  Eigen::MatrixXd Hunpen_nei;
  Eigen::MatrixXd Hlambdanei(kE+kbetaR+kbetaF + kwopt + 1, kE+kbetaR+kbetaF + kwopt + 1); // Hpen - Hunpen_nei

  Eigen::VectorXd Dnei(nei_list.size());
  Eigen::VectorXd Pnei(nei_list.size());

  // Eigen::VectorXd Dfull(nei_list.size());
  for (size_t i = 0; i < nei_list.size(); i++) {
    // Dfull(i) = modelobj.NegativeLogLikelihood_l_i(i);

    nei_vec = as<Eigen::VectorXd>(nei_list[i]);
    // std::cout << "nei_vec" << nei_vec.transpose() << std::endl;

    // compute Hunpen_nei
    Hunpen_nei = modelobj.prepare_NCV(nei_vec);
    Hlambdanei = Hpen - Hunpen_nei;

    // compute gunpen_nei from K
    gnei.setZero();
    for (size_t j = 0; j < nei_vec.size(); j++) {
      int j_int = static_cast<int>(nei_vec(j)) - 1; // R to C++ index
      gnei += Kleft.col(j_int);
    }

    beta_nei.col(i) = beta_mod - Hlambdanei.completeOrthogonalDecomposition().solve(gnei);


    Eigen::VectorXd beta_i = beta_nei.col(i);

    // for NCV loss
    Dnei(i) = modelobj.get_D_i(beta_i.segment(0, kE), beta_i.segment(kE, kwopt),
                               beta_i.segment(kE+kwopt, kbetaR), beta_i.segment(kE+kwopt+kbetaR, kbetaF), 
                               beta_i(kE+kwopt+kbetaR+kbetaF), static_cast<int>(i));
  }

  int MCR = 1000;
  Eigen::VectorXd p_i_vec(MCR);

  // single core version
  if(nthreads == 1) {

    std::mt19937 gen(123);
    std::normal_distribution<> dist(0, 1);

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigvec(Hlambdanei); // Both values and vectors
    Eigen::LLT<Eigen::MatrixXd> cholSolver(Hlambdanei);

    p_i_vec.setZero();
    Eigen::MatrixXd R_he_u_L_inv;
    for (size_t i = 0; i < nei_list.size(); i++) {
      Eigen::VectorXd beta_i = beta_nei.col(i);
      modelobj.setAlphaF(beta_i.segment(0, kE));
      modelobj.setPhi(beta_i.segment(kE, kwopt));
      modelobj.setBetaR(beta_i.segment(kE+kwopt, kbetaR));
      modelobj.setBetaF(beta_i.segment(kE+kwopt+kbetaR, kbetaF));
      modelobj.setLogTheta(beta_i(kE+kwopt+kbetaR+kbetaF));

      modelobj.derivative_coef();
      modelobj.derivative_he();
      modelobj.derivative_full();
      modelobj.prepare_AIC();

      nei_vec = as<Eigen::VectorXd>(nei_list[i]);
      // he_s_u_mat varies with nei_vec
      Hlambdanei = modelobj.IS_mat - modelobj.prepare_NCV(nei_vec);
      cholSolver.compute(Hlambdanei);
      if(cholSolver.info()!=Eigen::Success) {
        eigvec.compute(Hlambdanei); // Compute eigenvalues and vectors
        Eigen::VectorXd eigvals = eigvec.eigenvalues().array();
        Eigen::VectorXd invabseigvals(eigvals.size());
        for (int ii = 0; ii < eigvals.size(); ii++) invabseigvals(ii) = 1. / max(abs(eigvals(ii)), 1e-3);
        R_he_u_L_inv = eigvec.eigenvectors() * (invabseigvals.cwiseSqrt().asDiagonal());
        // if(verbose) {
        //   std::cout << "Warning: HLambdanei is not positive definite for neighbor " << i + 1 << " . Using eigen decomposition to compute the inverse of Cholesky factor." << std::endl;
        // }
      } else {
        Eigen::MatrixXd chol_L = cholSolver.matrixL();
        R_he_u_L_inv = invertL(chol_L).transpose();
      }

      Eigen::VectorXd zjoint(kE+kbetaR+kbetaF + kwopt + 1);



      p_i_vec.setZero();
      for(int r = 0; r < MCR; r++) {
        // Jointly sample
        for (int j = 0; j < kE+kbetaR+kbetaF + kwopt + 1; j++) {
          zjoint(j) = dist(gen);
        }
        Eigen::VectorXd samplejoint = beta_i + R_he_u_L_inv * zjoint;
        // get alpha_f
        Eigen::VectorXd R_alpha_f_sample = samplejoint.segment(0, kE);


        // get phi
        Eigen::VectorXd R_phi_sample = samplejoint.segment(kE, kwopt);
        Eigen::VectorXd R_phiKa_sample = modelobj.K * R_phi_sample + modelobj.a;


        // get betaR
        Eigen::VectorXd R_betaR_sample = samplejoint.segment(kE+kwopt, kbetaR);
        // get betaF
        Eigen::VectorXd R_betaF_sample = samplejoint.segment(kE+kwopt+kbetaR, kbetaF);
        // get log_theta
        double R_log_theta_sample = samplejoint(kE+kwopt+kbetaR+kbetaF);

        double p_i = modelobj.get_p_i(R_alpha_f_sample, R_phi_sample, R_betaR_sample, R_betaF_sample, R_log_theta_sample, static_cast<int>(i));

        p_i_vec(r) = p_i;

      }
      // PneiMat.col(i) = p_i_vec;
      Pnei(i) = p_i_vec.mean();

      // print if is multiple of 100
      if(verbose) {
        if ((i + 1) % 100 == 0) {
          std::cout << "calculate NCV loss and predictive density: for neighbor " << i + 1 << " / " << nei_list.size() << std::endl;
        }
      }
    }
    // END single core version
  }

  if(nthreads > 1) {

    

    // openMP version
    const size_t N = nei_list.size();
    std::vector<Eigen::VectorXd> nei_vecs(N);
    for (size_t i = 0; i < N; ++i) nei_vecs[i] = as<Eigen::VectorXd>(nei_list[i]);

    #ifdef _OPENMP
      omp_set_num_threads(nthreads);
    #endif

    #ifdef _OPENMP
      if(verbose) {
        std::cout << "OpenMP is ON" << std::endl;
        std::cout << "Using " << nthreads << " threads for NCV loss and predictive density calculation." << std::endl;
      }
    #else
      std::cout << "Warnings: OpenMP is OFF. Install OpenMP to enable parallel processing." << std::endl;
    #endif

    Eigen::setNbThreads(1);
    #pragma omp parallel
    {
    
    Model local_model(modelobj);  // one per thread
    Eigen::VectorXd zjoint(kE+kbetaR+kbetaF + kwopt + 1);
    Eigen::VectorXd local_p_i_vec(MCR);

    #pragma omp for schedule(static)
    for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(N); ++i) {
      // Model local_model(modelobj);


      std::mt19937 gen(123);
      std::normal_distribution<> dist(0, 1);



      const Eigen::Ref<const Eigen::VectorXd> beta_i = beta_nei.col(i);

      local_model.setAlphaF(beta_i.segment(0, kE));
      local_model.setPhi(beta_i.segment(kE, kwopt));
      local_model.setBetaR(beta_i.segment(kE + kwopt, kbetaR));
      local_model.setBetaF(beta_i.segment(kE + kwopt + kbetaR, kbetaF));
      local_model.setLogTheta(beta_i(kE + kwopt + kbetaR + kbetaF));

      local_model.derivative_coef();
      local_model.derivative_he();
      local_model.derivative_full();
      local_model.prepare_AIC();

      Eigen::MatrixXd local_Hlambdanei = local_model.IS_mat - local_model.prepare_NCV(nei_vecs[i]);
      Eigen::MatrixXd R_he_u_L_inv;

      Eigen::LLT<Eigen::MatrixXd> cholSolver(local_Hlambdanei);
      if(cholSolver.info()!=Eigen::Success) {
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigvec(local_Hlambdanei); // Both values and vectors
        Eigen::VectorXd eigvals = eigvec.eigenvalues().array();
        Eigen::VectorXd invabseigvals(eigvals.size());
        for (int ii = 0; ii < eigvals.size(); ii++) invabseigvals(ii) = 1. / max(abs(eigvals(ii)), 1e-3);
        R_he_u_L_inv = eigvec.eigenvectors() * (invabseigvals.cwiseSqrt().asDiagonal());
        // if(verbose) {
        //   std::cout << "Warning: local_Hlambdanei is not positive definite for neighbor " << i + 1 << " . Using eigen decomposition to compute the inverse of Cholesky factor." << std::endl;
        // }
      } else {
        Eigen::MatrixXd chol_L = cholSolver.matrixL();
        R_he_u_L_inv = invertL(chol_L).transpose();
      }

      // Eigen::VectorXd zjoint(kE+kbetaR+kbetaF + kwopt + 1);
      // Eigen::VectorXd local_p_i_vec(MCR);
      local_p_i_vec.setZero();

      for(int r = 0; r < MCR; r++) {
        // Jointly sample
        for (int j = 0; j < kE+kbetaR+kbetaF + kwopt + 1; j++) {
          zjoint(j) = dist(gen);
        }
        Eigen::VectorXd samplejoint = beta_i + R_he_u_L_inv * zjoint;
        // get alpha_f
        Eigen::VectorXd R_alpha_f_sample = samplejoint.segment(0, kE);


        // get phi
        Eigen::VectorXd R_phi_sample = samplejoint.segment(kE, kwopt);
        Eigen::VectorXd R_phiKa_sample = local_model.K * R_phi_sample + local_model.a;

        // get betaR
        Eigen::VectorXd R_betaR_sample = samplejoint.segment(kE+kwopt, kbetaR);
        // get betaF
        Eigen::VectorXd R_betaF_sample = samplejoint.segment(kE+kwopt+kbetaR, kbetaF);
        // get log_theta
        double R_log_theta_sample = samplejoint(kE+kwopt+kbetaR+kbetaF);

        double p_i = local_model.get_p_i(R_alpha_f_sample, R_phi_sample, R_betaR_sample, R_betaF_sample, R_log_theta_sample, static_cast<int>(i));

        local_p_i_vec(r) = p_i;
      }
      Pnei(i) = local_p_i_vec.mean();
      // std::cout << "Pnei(" << i << ") = " << Pnei(i) << std::endl;
      // std::cout << "exp(-Dnei(" << i << ")) = " << exp(-Dnei(i)) << std::endl;
      // print if is multiple of 100
      if(verbose) {
        if ((i + 1) % 100 == 0) {
          std::cout << "calculate NCV loss and predictive density: for neighbor " << i + 1 << " / " << nei_list.size() << std::endl;
        }
      }
    }



    }
    // END openMP version
  }

  if(verbose) {
    if ((nei_list.size() + 1) % 100 != 0) {
      std::cout << "calculate NCV loss and predictive density: for neighbor " << nei_list.size() << " / " << nei_list.size() << std::endl;
    }
  }



  return List::create(Named("beta_nei") = beta_nei,
                      Named("beta_mod") = beta_mod,
                      Named("Dnei") = Dnei,
                      Named("Pnei") = Pnei
                      );

}

// [[Rcpp::export]]
List SLaceDLNMadditive(SEXP ptr, SEXP ptr_cf, bool verbose = false, bool aic = false, int nthreads = 1, Rcpp::Nullable<Rcpp::NumericMatrix> coef_samples = R_NilValue) {
  if(nthreads < 1) Rcpp::stop("nthreads must be at least 1.");
  #ifdef _OPENMP
    if(verbose && nthreads > 1) Rcpp::Rcout << "Using " << nthreads << " threads for deletion calculations.\n";
  #else
    if(nthreads > 1) Rcpp::Rcout << "Warning: OpenMP is OFF. Using one thread.\n";
  #endif
  Rcpp::XPtr<Model> modelobj_ptr(ptr);
  Model& modelobj = *modelobj_ptr;
  int n = modelobj.n;
  int kE = modelobj.kE;
  int kwopt = modelobj.kwopt;
  int kbetaR = modelobj.kbetaR;
  int kbetaF = modelobj.kbetaF;
  int q = kE + kwopt + kbetaR + kbetaF;
  Eigen::VectorXd beta(q);
  beta << modelobj.alpha_f, modelobj.phi, modelobj.betaR, modelobj.betaF;

  modelobj.derivative_coef();
  modelobj.derivative_he();
  modelobj.derivative_full();
  modelobj.prepare_AIC();
  Eigen::MatrixXd Hpen = modelobj.IS_mat.topLeftCorner(q, q);
  Eigen::MatrixXd score = modelobj.Kleft.topRows(q);
  Eigen::MatrixXd Xfix = modelobj.getXfix();
  Eigen::MatrixXd Xrand = modelobj.getXrand();
  Eigen::VectorXd Xoffset = modelobj.getXoffset();
  std::vector<Eigen::MatrixXd> B_inner = modelobj.getB_inner_list();
  std::vector<Eigen::VectorXd> knots_f = modelobj.getknots_f_list();
  std::vector<Eigen::MatrixXd> Zf = modelobj.getZf_list();
  if(ptr_cf == R_NilValue) Rcpp::stop("Counterfactual data are required.");
  Rcpp::XPtr<Model> cf_ptr(ptr_cf);
  Model& counterfactual = *cf_ptr;
  if(counterfactual.n != n || counterfactual.M != modelobj.M ||
     counterfactual.kE != kE || counterfactual.kwopt != kwopt ||
     counterfactual.kbetaR != kbetaR || counterfactual.kbetaF != kbetaF) {
    Rcpp::stop("Counterfactual data must retain the fitted records and model structure.");
  }
  Eigen::MatrixXd Xfix_cf = counterfactual.getXfix();
  Eigen::MatrixXd Xrand_cf = counterfactual.getXrand();
  Eigen::VectorXd Xoffset_cf = counterfactual.getXoffset();
  std::vector<Eigen::MatrixXd> B_inner_cf = counterfactual.getB_inner_list();
  std::vector<Eigen::VectorXd> knots_f_cf = counterfactual.getknots_f_list();
  std::vector<Eigen::MatrixXd> Zf_cf = counterfactual.getZf_list();

  // Evaluate only the requested records. Normalize the lag weights once per call.
  auto predict_eta = [&](const Eigen::VectorXd& beta_i, const Eigen::VectorXi& rows,
                        bool intervention = false) {
    const Model& prediction_model = intervention ? counterfactual : modelobj;
    const Eigen::MatrixXd& Xfix_i = intervention ? Xfix_cf : Xfix;
    const Eigen::MatrixXd& Xrand_i = intervention ? Xrand_cf : Xrand;
    const Eigen::VectorXd& Xoffset_i = intervention ? Xoffset_cf : Xoffset;
    const auto& B_inner_i = intervention ? B_inner_cf : B_inner;
    const auto& knots_f_i = intervention ? knots_f_cf : knots_f;
    const auto& Zf_i = intervention ? Zf_cf : Zf;
    Eigen::VectorXd phiKa = prediction_model.K * beta_i.segment(kE, kwopt) + prediction_model.a;
    Eigen::VectorXd alpha_w(prediction_model.kw);
    for(int m = 0; m < prediction_model.M; m++) {
      Eigen::VectorXd wl(prediction_model.kwp);
      wl(0) = 1.0;
      wl.tail(prediction_model.kwp - 1) = phiKa.segment(m * (prediction_model.kwp - 1), prediction_model.kwp - 1);
      alpha_w.segment(m * prediction_model.kwp, prediction_model.kwp) = wl / sqrt(wl.dot(prediction_model.Dw * wl));
    }
    Eigen::VectorXd eta_values(rows.size());
    for(int r = 0; r < rows.size(); r++) {
      int i = rows(r);
      double eta = Xfix_i.row(i).dot(beta_i.tail(kbetaF)) +
        Xrand_i.row(i).dot(beta_i.segment(kE + kwopt, kbetaR)) + Xoffset_i(i);
      for(int m = 0; m < prediction_model.M; m++) {
        double E = B_inner_i.at(m).row(i).dot(
          alpha_w.segment(m * prediction_model.kwp, prediction_model.kwp));
        eta += BsplinevecCon(E, knots_f_i.at(m), 4, Zf_i.at(m)).dot(
          beta_i.segment(m * prediction_model.kEp, prediction_model.kEp));
      }
      eta_values(r) = eta;
    }
    return eta_values;
  };

  Eigen::VectorXi rows = Eigen::VectorXi::LinSpaced(n, 0, n - 1);
  auto log_sum_exp = [](const Eigen::VectorXd& eta) {
    double m = eta.maxCoeff();
    return m + std::log((eta.array() - m).exp().sum());
  };
  auto mortality_ratio = [&](const Eigen::VectorXd& coef) {
    return std::exp(log_sum_exp(predict_eta(coef, rows, true)) -
                    log_sum_exp(predict_eta(coef, rows)));
  };
  double delta = mortality_ratio(beta);

  if(aic) {
    Model evaluation(modelobj);
    auto criterion = [&](Model& evaluation, int deleted) {
      evaluation.derivative_coef();
      evaluation.derivative_he();
      evaluation.derivative_full();
      evaluation.prepare_AIC();
      double nll = evaluation.NegLogL_l;
      Eigen::MatrixXd H = evaluation.IS_mat;
      Eigen::MatrixXd I = evaluation.I_mat;
      Eigen::MatrixXd Khat = evaluation.Khat;
      if(deleted >= 0) {
        Eigen::VectorXd nei(1);
        nei(0) = deleted + 1;
        Eigen::MatrixXd Hi = evaluation.prepare_NCV(nei);
        H -= Hi;
        I -= Hi;
        Khat -= evaluation.Kleft.col(deleted) * evaluation.Kleft.col(deleted).transpose();
        nll -= evaluation.get_D_i(evaluation.alpha_f, evaluation.phi,
                                  evaluation.betaR, evaluation.betaF,
                                  evaluation.log_theta, deleted);
      }
      // Preserve the existing AIC EDF, including the dispersion coordinate.
      Eigen::LDLT<Eigen::MatrixXd> solver(H);
      Eigen::VectorXd out(2);
      out << 2.0 * nll + 2.0 * solver.solve(I).trace(),
             2.0 * nll + 2.0 * solver.solve(Khat).trace();
      return out;
    };
    Eigen::VectorXd aic_full = criterion(evaluation, -1);
    Eigen::MatrixXd aic_loo(n, 2);
    Eigen::VectorXd delta_loo(n);
    if(coef_samples.isNull()) Rcpp::stop("AICdata() requires stored coefficient samples.");
    Eigen::MatrixXd samples = Rcpp::as<Eigen::MatrixXd>(coef_samples.get());
    if(samples.rows() < 2 || samples.cols() != q) {
      Rcpp::stop("Coefficient samples must have at least two rows and match the fitted coefficients.");
    }
    Eigen::VectorXd delta_sample(samples.rows());
    for(int j = 0; j < samples.rows(); j++) {
      if(j % 100 == 0) Rcpp::checkUserInterrupt();
      Eigen::VectorXd beta_sample = samples.row(j).transpose();
      delta_sample(j) = mortality_ratio(beta_sample);
    }

    Rcpp::checkUserInterrupt();
    #ifdef _OPENMP
      #pragma omp parallel num_threads(nthreads) if(nthreads > 1)
    #endif
    {
      Model local_model(modelobj), local_evaluation(modelobj);
      Eigen::VectorXd nei(1);
      #ifdef _OPENMP
        #pragma omp for schedule(static)
      #endif
      for(int i = 0; i < n; i++) {
        nei(0) = i + 1;
        Eigen::MatrixXd Hdeleted = Hpen - local_model.prepare_NCV(nei).topLeftCorner(q, q);
        Eigen::VectorXd beta_i = beta - Hdeleted.completeOrthogonalDecomposition().solve(score.col(i));
        delta_loo(i) = mortality_ratio(beta_i);
        local_evaluation.setAlphaF(beta_i.head(kE));
        local_evaluation.setPhi(beta_i.segment(kE, kwopt));
        local_evaluation.setBetaR(beta_i.segment(kE + kwopt, kbetaR));
        local_evaluation.setBetaF(beta_i.tail(kbetaF));
        aic_loo.row(i) = criterion(local_evaluation, i).transpose();
        if(verbose && (i + 1) % 100 == 0) {
          #ifdef _OPENMP
            #pragma omp critical
          #endif
          {
            std::cout << "AIC deletion " << i + 1 << " / " << n << std::endl;
          }
        }
      }
    }
    Rcpp::checkUserInterrupt();
    if(verbose) Rcpp::Rcout << "AIC deletion " << n << " / " << n << "\n";
    return List::create(Named("aic") = aic_full, Named("aic.loo") = aic_loo,
                        Named("delta") = delta, Named("delta.loo") = delta_loo,
                        Named("delta.sample") = delta_sample);
  }

  List cf = List::create(Named("B_inner") = B_inner_cf,
                         Named("knots_f") = knots_f_cf, Named("Zf") = Zf_cf,
                         Named("Xfix") = Xfix_cf, Named("Xrand") = Xrand_cf,
                         Named("offset") = Xoffset_cf,
                         Named("K") = counterfactual.K, Named("a") = counterfactual.a,
                         Named("Dw") = counterfactual.Dw);
  if(verbose) Rcpp::Rcout << "Super Learner preparation complete.\n";
  return List::create(Named("beta") = beta, Named("H") = Hpen,
                      Named("score") = score, Named("cf") = cf,
                      Named("delta") = delta);
}

struct SLState {
  std::unique_ptr<Model> model;
  Eigen::VectorXd beta, mu, offset, offset_cf, delta_loo;
  Eigen::Vector2d log_total;
  Eigen::MatrixXd H, score, Xfix, Xrand, Xfix_cf, Xrand_cf, K_cf, Dw_cf;
  Eigen::MatrixXd beta_fold_loo, log_total_loo;
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> mu_lto;
  Eigen::VectorXd a_cf;
  std::vector<Eigen::MatrixXd> B, B_cf, Zf, Zf_cf, Hfold;
  std::vector<Eigen::VectorXd> knots, knots_cf, scorefold;
  std::vector<std::vector<int>> rows;
  std::vector<int> fold;
  double delta;

  SLState(List data) {
    List input = data["input"];
    Eigen::VectorXd alpha_f = as<Eigen::VectorXd>(input["alpha_f"]);
    Eigen::VectorXd phi = as<Eigen::VectorXd>(input["phi"]);
    Eigen::VectorXd betaR = as<Eigen::VectorXd>(input["betaR"]);
    Eigen::VectorXd betaF = as<Eigen::VectorXd>(input["betaF"]);
    Eigen::VectorXd smoothing = as<Eigen::VectorXd>(input["log_smoothing"]);
    model.reset(new Model(as<Eigen::VectorXd>(input["y"]),
                          convertListToVectorEigenMatrixXd(input["B_inner"]),
                          convertListToVectorEigenVectorXd(input["knots_f"]),
                          as<Eigen::MatrixXd>(input["Sw"]),
                          convertListToVectorEigenMatrixXd(input["Sf"]),
                          as<Eigen::MatrixXd>(input["Dw"]),
                          as<Eigen::MatrixXd>(input["Xrand"]),
                          as<Eigen::MatrixXd>(input["Xfix"]),
                          convertListToVectorEigenMatrixXd(input["Zf"]),
                          as<Eigen::VectorXd>(input["offset"]),
                          as<Eigen::VectorXd>(input["r"]),
                          as<Eigen::MatrixXd>(input["K"]),
                          as<Eigen::VectorXd>(input["a"]), alpha_f, phi,
                          as<double>(input["log_theta"]),
                          as<Eigen::VectorXd>(input["log_smoothing_f"]),
                          as<Eigen::VectorXd>(input["log_smoothing_w"]),
                          betaR, betaF, smoothing));
    beta = as<Eigen::VectorXd>(data["beta"]);
    H = as<Eigen::MatrixXd>(data["H"]);
    score = as<Eigen::MatrixXd>(data["score"]);
    delta = as<double>(data["delta"]);
    B = model->getB_inner_list();
    knots = model->getknots_f_list();
    Zf = model->getZf_list();
    Xfix = model->getXfix();
    Xrand = model->getXrand();
    offset = model->getXoffset();
    List cf = data["cf"];
    B_cf = convertListToVectorEigenMatrixXd(cf["B_inner"]);
    knots_cf = convertListToVectorEigenVectorXd(cf["knots_f"]);
    Zf_cf = convertListToVectorEigenMatrixXd(cf["Zf"]);
    Xfix_cf = as<Eigen::MatrixXd>(cf["Xfix"]);
    Xrand_cf = as<Eigen::MatrixXd>(cf["Xrand"]);
    offset_cf = as<Eigen::VectorXd>(cf["offset"]);
    K_cf = as<Eigen::MatrixXd>(cf["K"]);
    a_cf = as<Eigen::VectorXd>(cf["a"]);
    Dw_cf = as<Eigen::MatrixXd>(cf["Dw"]);
  }

  Eigen::VectorXd predict(const Eigen::VectorXd& coef, const std::vector<int>& rows,
                          bool intervention = false) {
    const auto& Bi = intervention ? B_cf : B;
    const auto& knot = intervention ? knots_cf : knots;
    const auto& Zi = intervention ? Zf_cf : Zf;
    const auto& XF = intervention ? Xfix_cf : Xfix;
    const auto& XR = intervention ? Xrand_cf : Xrand;
    const auto& off = intervention ? offset_cf : offset;
    const auto& K = intervention ? K_cf : model->K;
    const auto& a = intervention ? a_cf : model->a;
    const auto& Dw = intervention ? Dw_cf : model->Dw;
    int kE = model->kE, kwopt = model->kwopt;
    Eigen::VectorXd phiKa = K * coef.segment(kE, kwopt) + a;
    Eigen::VectorXd alpha_w(model->kw);
    for(int m = 0; m < model->M; m++) {
      Eigen::VectorXd wl(model->kwp);
      wl(0) = 1.0;
      wl.tail(model->kwp - 1) = phiKa.segment(m * (model->kwp - 1), model->kwp - 1);
      alpha_w.segment(m * model->kwp, model->kwp) = wl / sqrt(wl.dot(Dw * wl));
    }
    Eigen::VectorXd eta(rows.size());
    for(size_t r = 0; r < rows.size(); r++) {
      int i = rows[r];
      eta(r) = XF.row(i).dot(coef.tail(model->kbetaF)) +
        XR.row(i).dot(coef.segment(kE + kwopt, model->kbetaR)) + off(i);
      for(int m = 0; m < model->M; m++) {
        double E = Bi.at(m).row(i).dot(alpha_w.segment(m * model->kwp, model->kwp));
        eta(r) += BsplinevecCon(E, knot.at(m), 4, Zi.at(m)).dot(
          coef.segment(m * model->kEp, model->kEp));
      }
    }
    return eta;
  }

  double ratio(const Eigen::VectorXd& coef, double& log_observed, double& log_cf) {
    std::vector<int> all(model->n);
    std::iota(all.begin(), all.end(), 0);
    Eigen::VectorXd eta = predict(coef, all);
    Eigen::VectorXd eta_cf = predict(coef, all, true);
    double m = eta.maxCoeff(), m_cf = eta_cf.maxCoeff();
    log_observed = m + std::log((eta.array() - m).exp().sum());
    log_cf = m_cf + std::log((eta_cf.array() - m_cf).exp().sum());
    return std::exp(log_cf - log_observed);
  }
};

// [[Rcpp::export]]
List SLinit(List data, IntegerVector fold, int nthreads = 1, bool verbose = false) {
  Rcpp::XPtr<SLState> ptr(new SLState(data), true);
  SLState& state = *ptr;
  int n = state.model->n, q = state.beta.size();
  state.fold = as<std::vector<int>>(fold);
  int K = fold.size() ? Rcpp::max(fold) : 0;
  state.mu.resize(n);
  state.delta_loo.resize(n);
  state.log_total_loo.resize(n, 2);
  state.ratio(state.beta, state.log_total(0), state.log_total(1));
  if(K) {
    state.rows.resize(K);
    for(int i = 0; i < n; i++) state.rows[fold[i] - 1].push_back(i);
    state.beta_fold_loo.resize(q, static_cast<Eigen::Index>(n) * (K - 1));
    for(int v = 0; v < K; v++) {
      Rcpp::checkUserInterrupt();
      const auto& rows = state.rows[v];
      Eigen::MatrixXd Hv = Eigen::MatrixXd::Zero(q, q);
      Eigen::VectorXd sv = Eigen::VectorXd::Zero(q), nei(1);
      for(size_t r = 0; r < rows.size(); r++) {
        if(r % 100 == 0) Rcpp::checkUserInterrupt();
        nei(0) = rows[r] + 1;
        Hv += state.model->prepare_NCV(nei).topLeftCorner(q, q);
        sv += state.score.col(rows[r]);
      }
      state.Hfold.push_back(Hv);
      state.scorefold.push_back(sv);
      Eigen::VectorXd coef = state.beta - (state.H - Hv).completeOrthogonalDecomposition().solve(sv);
      Eigen::VectorXd eta = state.predict(coef, rows);
      for(size_t r = 0; r < rows.size(); r++) state.mu(rows[r]) = std::exp(eta(r));
    }
  } else {
    state.mu_lto.resize(n, n);
    state.mu_lto.diagonal().setConstant(NA_REAL);
  }

  Rcpp::checkUserInterrupt();
  #ifdef _OPENMP
    #pragma omp parallel num_threads(nthreads) if(nthreads > 1)
  #endif
  {
    Eigen::VectorXd nei(1), pair(2);
    #ifdef _OPENMP
      #pragma omp for schedule(static, 1)
    #endif
    for(int i = 0; i < n; i++) {
      nei(0) = i + 1;
      Eigen::MatrixXd Hi;
      #ifdef _OPENMP
        #pragma omp critical
      #endif
      {
        Hi = state.model->prepare_NCV(nei).topLeftCorner(q, q);
      }
      Eigen::VectorXd coef = state.beta - (state.H - Hi).completeOrthogonalDecomposition().solve(state.score.col(i));
      state.delta_loo(i) = state.ratio(coef, state.log_total_loo(i, 0), state.log_total_loo(i, 1));
      if(K) {
        int own = state.fold[i] - 1;
        for(int v = 0; v < K; v++) {
          if(v == own) continue;
          Eigen::VectorXd sv = state.scorefold[v] + state.score.col(i);
          Eigen::Index column = static_cast<Eigen::Index>(i) * (K - 1) + v - (v > own);
          state.beta_fold_loo.col(column) = state.beta - (state.H - state.Hfold[v] - Hi).
            completeOrthogonalDecomposition().solve(sv);
        }
      } else {
        state.mu(i) = std::exp(state.predict(coef, std::vector<int>{i})(0));
        for(int j = i + 1; j < n; j++) {
          pair << i + 1, j + 1;
          Eigen::MatrixXd Hij;
          #ifdef _OPENMP
            #pragma omp critical
          #endif
          {
            Hij = state.model->prepare_NCV(pair).topLeftCorner(q, q);
          }
          Eigen::VectorXd beta = state.beta - (state.H - Hij).
            completeOrthogonalDecomposition().solve(state.score.col(i) + state.score.col(j));
          Eigen::VectorXd eta = state.predict(beta, std::vector<int>{i, j});
          state.mu_lto(i, j) = std::exp(eta(1));
          state.mu_lto(j, i) = std::exp(eta(0));
        }
      }
      if(verbose && (i + 1) % 100 == 0) {
        #ifdef _OPENMP
          #pragma omp critical
        #endif
        {
          std::cout << "Super Learner preparation " << i + 1 << " / " << n << std::endl;
        }
      }
    }
  }
  Rcpp::checkUserInterrupt();
  if(verbose) Rcpp::Rcout << "Super Learner preparation " << n << " / " << n << "\n";
  return List::create(Named("ptr") = ptr, Named("mu") = state.mu,
                      Named("delta") = state.delta,
                      Named("log.total") = NumericVector::create(state.log_total(0), state.log_total(1)));
}

// [[Rcpp::export]]
List SLdelete(SEXP ptr, int i, int nthreads = 1) {
  Rcpp::XPtr<SLState> state_ptr(ptr);
  SLState& state = *state_ptr;
  int n = state.model->n, q = state.beta.size(), K = state.rows.size();
  i--;
  Eigen::VectorXd mu(n - 1);
  Rcpp::checkUserInterrupt();
  if(K == 0) {
    mu.head(i) = state.mu_lto.row(i).head(i).transpose();
    mu.tail(n - i - 1) = state.mu_lto.row(i).tail(n - i - 1).transpose();
    return List::create(Named("mu") = mu, Named("delta") = state.delta_loo(i),
                        Named("log.total") = NumericVector::create(state.log_total_loo(i, 0), state.log_total_loo(i, 1)));
  }

  Eigen::MatrixXd coef(q, K), alpha_w(state.model->kw, K);
  int own = state.fold[i] - 1;
  for(int v = 0; v < K; v++) {
    if(v == own) continue;
    Eigen::Index column = static_cast<Eigen::Index>(i) * (K - 1) + v - (v > own);
    coef.col(v) = state.beta_fold_loo.col(column);
    Eigen::VectorXd phiKa = state.model->K * coef.col(v).segment(state.model->kE, state.model->kwopt) + state.model->a;
    for(int m = 0; m < state.model->M; m++) {
      Eigen::VectorXd wl(state.model->kwp);
      wl(0) = 1.0;
      wl.tail(state.model->kwp - 1) = phiKa.segment(m * (state.model->kwp - 1), state.model->kwp - 1);
      alpha_w.col(v).segment(m * state.model->kwp, state.model->kwp) = wl / sqrt(wl.dot(state.model->Dw * wl));
    }
  }
  #ifdef _OPENMP
    #pragma omp parallel num_threads(nthreads) if(nthreads > 1)
  #endif
  {
    #ifdef _OPENMP
      #pragma omp for schedule(static)
    #endif
    for(int j = 0; j < n; j++) {
      if(j == i) continue;
      int out = j - (j > i);
      int v = state.fold[j] - 1;
      if(state.fold[j] == state.fold[i]) {
        mu(out) = state.mu(j);
        continue;
      }
      double eta = state.Xfix.row(j).dot(coef.col(v).tail(state.model->kbetaF)) +
        state.Xrand.row(j).dot(coef.col(v).segment(state.model->kE + state.model->kwopt, state.model->kbetaR)) + state.offset(j);
      for(int m = 0; m < state.model->M; m++) {
        double E = state.B.at(m).row(j).dot(alpha_w.col(v).segment(m * state.model->kwp, state.model->kwp));
        eta += BsplinevecCon(E, state.knots.at(m), 4, state.Zf.at(m)).dot(
          coef.col(v).segment(m * state.model->kEp, state.model->kEp));
      }
      mu(out) = std::exp(eta);
    }
  }
  Rcpp::checkUserInterrupt();
  return List::create(Named("mu") = mu, Named("delta") = state.delta_loo(i),
                      Named("log.total") = NumericVector::create(state.log_total_loo(i, 0), state.log_total_loo(i, 1)));
}
