#include "RANS.hpp"
#include <algorithm>
#include <iostream>
#include <cmath>
#include "Communication.hpp"
#include "Discretization.hpp"



RANS::RANS(int imax, int jmax, double NUTURBI, double KI, double nu, double dx, double dy, double gamma):
    _nu(nu),
    _dx(dx),
    _dy(dy),
    _gamma(gamma){
    _RS = Matrix<double>(imax + 2, jmax + 2, 0.0);
    _K = Matrix<double>(imax + 2, jmax + 2, KI);
    _NUTURB =Matrix<double>(imax + 2, jmax + 2, NUTURBI);
    
    _NUEFF = Matrix<double>(imax + 2, jmax + 2, nu + NUTURBI);
    _PK = Matrix<double>(imax + 2, jmax + 2, 0.0);
}


double RANS::convection_A(const Matrix<double> &A, const Matrix<double> &U, const Matrix<double> &V, int i,
                                    int j) {

    double duAdx =
        1 / _dx * ((U(i, j) * Discretization::interpolate(A, i, j, 1, 0)) - (U(i - 1, j) * Discretization::interpolate(A, i - 1, j, 1, 0))) +
        _gamma / _dx *
            ((std::abs(U(i, j)) * (A(i, j) - A(i + 1, j)) / 2) - (std::abs(U(i - 1, j)) * (A(i - 1, j) - A(i, j)) / 2));
    double duAdy =
        1 / _dy * ((V(i, j) * Discretization::interpolate(A, i, j, 0, 1)) - (V(i, j - 1) * Discretization::interpolate(A, i, j - 1, 0, 1))) +
        _gamma / _dy *
            ((std::abs(V(i, j)) * (A(i, j) - A(i, j + 1)) / 2) - (std::abs(V(i, j - 1)) * (A(i, j - 1) - A(i, j)) / 2));

    double result = duAdx + duAdy;
    return result;
}


double RANS::diffusion_RANS(const Matrix<double> &A, const Matrix<double> &NUSCALED, int i, int j) {
    //double x_result = NUSCALED(i + 1, j) * (A(i + 1, j) - A(i, j)) - NUSCALED(i, j) * (A(i, j) - A(i - 1, j));
    //double y_result = NUSCALED(i, j + 1) * (A(i, j + 1) - A(i, j)) - NUSCALED(i, j) * (A(i, j) - A(i, j - 1));
    //double result = x_result / (_dx * _dx) + y_result / (_dy * _dy);
    //modify of diffusion_RANS (Joyce)

    double x = (NUSCALED(i + 1, j) - NUSCALED(i, j)) * (A(i+1, j) - A(i,j));
    double y = (NUSCALED(i, j+1) - NUSCALED(i, j)) * (A(i, j+1) - A(i,j));

    double result = NUSCALED(i, j) * Discretization::laplacian(A, i, j) + x / (_dx * _dx) + y / (_dy * _dy);
    return result;
}

double RANS::calculate_PK(const Matrix<double> &NUTURB, const Matrix<double> &U, const Matrix<double> &V, int i, int j) {
    double dudx = (U(i,j) - U(i-1,j)) / _dx;
    double dvdy = (V(i,j) - V(i,j-1)) / _dy;

    double dudy = (Discretization::interpolate(U, i, j+1, 1, 0) - Discretization::interpolate(U, i, j-1, 1, 0)) / (2 * _dy);
    double dvdx = (Discretization::interpolate(V, i+1, j, 0, 1) - Discretization::interpolate(V, i-1, j, 0, 1)) / (2 * _dx);

    double strain_sq = 2.0 * dudx * dudx + 2.0 * dvdy * dvdy + (dudy + dvdx) * (dudy + dvdx); // double check discretization
   
    double result = NUTURB(i,j) * strain_sq;
    return result;
}

K_EPS::K_EPS(int imax, int jmax, double NUTURBI, double EPSTI, double KI, double nu, double dx, double dy, double gamma,
             double C_mu, double sigma_k_keps, double sigma_epst, double C_1epst, double C_2epst): RANS(imax,
             jmax, NUTURBI, KI,  nu, dx,  dy, gamma),
    _C_mu(C_mu), _sigma_k_keps(sigma_k_keps), _sigma_epst(sigma_epst), _C_1epst(C_1epst), _C_2epst(C_2epst){

    _NUSCALEDK = Matrix<double>(imax + 2, jmax + 2, nu + NUTURBI / sigma_k_keps);
    _NUSCALEDEPST= Matrix<double>(imax + 2, jmax + 2, nu + NUTURBI / sigma_epst);
    _EPST = Matrix<double>(imax + 2, jmax + 2, EPSTI);}



///RANS

void K_EPS::calculate_nueffs(const Grid &grid, double dt, Matrix<double> &U, Matrix<double> &V, Matrix<double> &NUEFF){ // TODO: UPDATE k and epst
        // deep copies of k and epsilon (perhaps replace with suggestion at T)
        Matrix<double> K_curr(grid.size_x() + 2, grid.size_y() + 2, 0);
        Matrix<double> EPST_curr(grid.size_x() + 2, grid.size_y() + 2, 0);
        Matrix<double> NUTurb_curr(grid.size_x() + 2, grid.size_y() + 2, 0);        // if you use NUTURB in calculate_PK
        Matrix<double> NuSK_curr(grid.size_x() + 2, grid.size_y() + 2, 0);     // if your diffusion stencil is using it
        Matrix<double> NuSE_curr(grid.size_x() + 2, grid.size_y() + 2, 0);
        //Matrix<double> U_curr(grid.size_x() + 2, grid.size_y() + 2, 0);
        //Matrix<double> V_curr(grid.size_x() + 2, grid.size_y() + 2, 0);

        
        

        // 2) Halo‐exchange all old fields
        Communication::communicate(_K);
        Communication::communicate(_EPST);
        Communication::communicate(_NUTURB);
        Communication::communicate(_NUSCALEDK);
        Communication::communicate(_NUSCALEDEPST);
        Communication::communicate(U);      // assuming U and V are also members
        Communication::communicate(V);

        for (auto i = 0; i < grid.size_x()+ 2; i++) {
            for (auto j = 0; j < grid.size_y() + 2; j++) {
                K_curr(i, j) = _K(i, j);
                EPST_curr(i, j) = _EPST(i, j);
                NUTurb_curr(i,j) = _NUTURB(i,j);
                NuSK_curr(i, j) = _NUSCALEDK(i,j);
                NuSE_curr(i, j) = _NUSCALEDEPST(i,j);
                //U_curr(i,j) = U(i,j);
                //V_curr(i,j) = V(i,j);
            }
        }

        for (auto currentCell : grid.fluid_cells()) {
            const int i = currentCell->i();
            const int j = currentCell->j();

            // calculate production matrix Pk (rate-of-deformation)
            _PK(i, j) = calculate_PK(NUTurb_curr, U, V, i, j);

            // calculate k
            _K(i, j) = dt * (diffusion_RANS(K_curr, NuSK_curr, i, j)  -
                              convection_A(K_curr, U, V, i, j) + _PK(i, j) - EPST_curr(i, j)) +
                       K_curr(i, j);
            if(_K(i,j) < 0 )    
            {std::cout << "K = " << _K(i,j) << '\n';}
            
            //std::cout << "K = " << _K(i,j) << '\n';


            // calculate epsilon
            
            //_K(i,j) = std::max(_K(i, j), 1e-4); 
            //K_curr(i,j) = std::max(K_curr(i, j), 1e-4);

            _EPST(i, j) = dt * (diffusion_RANS(EPST_curr, NuSE_curr, i, j) -
                              convection_A(EPST_curr, U, V, i, j) +
                            _C_1epst * EPST_curr(i, j) / _K(i,j) * _PK(i, j) -
                            _C_2epst * EPST_curr(i, j) / _K(i,j) * EPST_curr(i, j)) +
                       EPST_curr(i, j);           
            
            if(_EPST(i,j) < 0){
            std::cout << "_EPST" << _EPST(i,j) << '\n';}
            
            // calculate turbulent viscosity
            
            
            //_EPST(i,j) = std::max(EPST_curr(i, j), 1e-6);
            
            _NUTURB(i, j) = (_C_mu * _K(i, j) * _K(i, j)) / _EPST(i,j);
            

            // calculate effective viscosity
            
            NUEFF(i, j) = _nu + _NUTURB(i, j);
            _NUSCALEDK(i, j) = _nu + _NUTURB(i, j) / _sigma_k_keps;
            _NUSCALEDEPST(i, j) = _nu + _NUTURB(i, j) / _sigma_epst;
            
            if(NUEFF(i, j) > 1e3){
                std::cout << "_EPST" << _EPST(i,j) << '\n';
                std::cout << "NUEFF" << NUEFF(i, j) << " , NUTURB =  " << _NUTURB(i, j) << '\n' ; 
                std::cout << "K = " << _K(i,j) << '\n';
                std::cout << '\n';
            }
            //std::cout << NUEFF(i, j) << " , " << _NUSCALEDK(i, j) << " , " << _NUSCALEDEPST(i, j) << '\n';

        }

        
    // exchange effective viscosity
    //what variables do I need to exchange?
    Communication::communicate(NUEFF);
    Communication::communicate(_NUSCALEDK);
    Communication::communicate(_NUSCALEDEPST);
    Communication::communicate(_NUTURB);
    Communication::communicate(_EPST);
    Communication::communicate(_K);
    //Communication::communicate(_PK);
   
    
}

K_Omega::K_Omega(int imax, int jmax, double NUTURBI, double OMEGAI, double KI, double nu, double dx, double dy, double gamma,
              double sigma_k_omega, double sigma_omega, double alpha_k_omega, double beta_k_omega): RANS(imax,
             jmax, NUTURBI, KI,  nu, dx,  dy, gamma),
     _sigma_k_omega(sigma_k_omega), _sigma_omega(sigma_omega), _alpha_k_omega(alpha_k_omega), _beta_k_omega(beta_k_omega){

    _NUSCALEDK = Matrix<double>(imax + 2, jmax + 2, nu + NUTURBI / sigma_k_omega);
    _NUSCALEDOMEGA = Matrix<double>(imax + 2, jmax + 2, nu + NUTURBI / sigma_omega);
    _OMEGA = Matrix<double>(imax + 2, jmax + 2, OMEGAI);

    }



///RANS

void K_Omega::calculate_nueffs(const Grid &grid, double dt, Matrix<double> &U, Matrix<double> &V, Matrix<double> &NUEFF){ // TODO: UPDATE k and epst
    // deep copies of k and epsilon (perhaps replace with suggestion at T)
    // deep copies of k and epsilon (perhaps replace with suggestion at T)
    Matrix<double> K_curr(grid.size_x() + 2, grid.size_y() + 2, 0);
    Matrix<double> OMEGA_curr(grid.size_x() + 2, grid.size_y() + 2, 0);
    for (auto i = 0; i < grid.size_x()+ 2; i++) {
        for (auto j = 0; j < grid.size_y() + 2; j++) {
            K_curr(i, j) = _K(i, j);
            OMEGA_curr(i, j) = _OMEGA(i, j);
        }
    }

    for (auto currentCell : grid.fluid_cells()) {
        const int i = currentCell->i();
        const int j = currentCell->j();

        // calculate production matrix Pk (rate-of-deformation)
        _PK(i, j) = calculate_PK(_NUTURB, U, V, i, j);

        // calculate k
        _K(i, j) = dt * (diffusion_RANS(K_curr, _NUSCALEDK, i, j)  -
                          convection_A(K_curr, U, V, i, j) + _PK(i, j) - OMEGA_curr(i, j)*_beta_k_omega*K_curr(i, j)) +
                   K_curr(i, j);

        // calculate epsilon
        double k_safe = std::max(K_curr(i, j), 1e-10); // prevent divide-by-zero
        _OMEGA(i, j) = dt * (diffusion_RANS(OMEGA_curr, _NUSCALEDOMEGA, i, j) -
                          convection_A(OMEGA_curr, U, V, i, j) +
                        _alpha_k_omega * OMEGA_curr(i, j) / _K(i, j) * _PK(i, j) -
                        _beta_k_omega * OMEGA_curr(i, j) * OMEGA_curr(i, j)) +
                   OMEGA_curr(i, j);

        // calculate turbulent viscosity
        double omega_safe = std::max(_OMEGA(i, j), 1e-10); // prevent divide-by-zero
        _NUTURB(i, j) = ( _K(i, j)) / omega_safe;

        // calculate effective viscosity
        NUEFF(i, j) = _nu + _NUTURB(i, j);

    }

    // exchange effective viscosity
    Communication::communicate(NUEFF);
}