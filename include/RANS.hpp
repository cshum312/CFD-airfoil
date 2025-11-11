#pragma once
#include "Datastructures.hpp"
#include "Grid.hpp"

class RANS {
public:
    RANS()=delete;
    RANS(int imax, int jmax, double NUTURBI, double KI, double nu, double dx, double dy, double gamma);

    double convection_A(const Matrix<double> &A, const Matrix<double> &U, const Matrix<double> &V, int i,
                                int j);
    double diffusion_RANS(const Matrix<double> &A, const Matrix<double> &NUSCALED, int i, int j);
    double calculate_PK(const Matrix<double> &NUTURB, const Matrix<double> &U, const Matrix<double> &V, int i, int j);

    virtual void calculate_nueffs(const Grid&, double,  Matrix<double>&,
                                 Matrix<double>&, Matrix<double>&) =0;
    virtual ~RANS() = default;
protected:
    Matrix<double> _RS;

    /// turbulence kinetic energy
    Matrix<double> _K;
    /// turbulent viscosity matrix
    Matrix<double> _NUTURB;
    /// effective viscosity matrix
    Matrix<double> _NUEFF;
    /// production term
    Matrix<double> _PK;

    /// kinematic viscosity
    double _nu;
    double _gamma;
    double _dx;
    double _dy;
};

class K_EPS: public RANS{
public:
    K_EPS(int imax, int jmax, double NUTURBI, double EPSTI, double KI, double nu, double dx, double dy, double gamma,
         double C_mu, double sigma_k_keps, double sigma_epst, double C_1epst, double C_2epst);
    void calculate_nueffs(const Grid &grid, double dt,  Matrix<double> &U,Matrix<double> &V, Matrix<double> &NUEFF) override;

private:
    double _C_mu;
    double _sigma_k_keps;
    double _sigma_epst;
    double _C_1epst;
    double _C_2epst;
    Matrix<double> _NUSCALEDK;
    Matrix<double> _NUSCALEDEPST;
    Matrix<double> _EPST;
};


class K_Omega: public RANS{
public:
    K_Omega(int imax, int jmax, double NUTURBI, double OMEGAI, double KI, double nu, double dx, double dy, double gamma,
              double sigma_k_omega, double sigma_omega, double alpha_k_omega, double beta_k_omega);
    void calculate_nueffs(const Grid &grid, double dt, Matrix<double> &U, Matrix<double> &V, Matrix<double> &NUEFF) override;

private:
    double _sigma_k_omega;
    double _sigma_omega;
    double _alpha_k_omega;
    double _beta_k_omega;
    Matrix<double> _NUSCALEDK;
    Matrix<double> _NUSCALEDOMEGA;
    Matrix<double> _OMEGA;
};

