#include <algorithm>
#include <iostream>
#include <memory>
#include <cassert>

#include "Communication.hpp"
#include "Fields.hpp"
#include "RANS.hpp"



Fields::Fields(double nu, double alpha, double beta, double dt, double dx, double dy, double gamma, double tau, int imax, int jmax, double UI, double VI,
               double PI, double TI, double gx, double gy, std::string energy_eq, double NUTURBI, double EPSTI, double KI,
               double C_mu, double sigma_k_keps, double sigma_epst, double C_1epst, double C_2epst, std::string methods,
               double OMEGAI,double sigma_k_omega, double sigma_omega, double alpha_k_omega, double beta_k_omega)
    : _nu(nu), _alpha(alpha), _beta(beta), _dt(dt), _tau(tau), _gx(gx), _gy(gy), _energy_eq(energy_eq),
    _C_mu(C_mu), _sigma_k_keps(sigma_k_keps), _sigma_epst(sigma_epst), _C_1epst(C_1epst), _C_2epst(C_2epst),
    _OMEGAI(OMEGAI),_sigma_k_omega(sigma_k_omega), _sigma_omega(sigma_omega),_alpha_k_omega(alpha_k_omega), _beta_k_omega(beta_k_omega){
    _U = Matrix<double>(imax + 2, jmax + 2, UI);
    _V = Matrix<double>(imax + 2, jmax + 2, VI);
    _P = Matrix<double>(imax + 2, jmax + 2, PI);
    _T = Matrix<double>(imax + 2, jmax + 2, TI);

    _F = Matrix<double>(imax + 2, jmax + 2, 0.0);
    _G = Matrix<double>(imax + 2, jmax + 2, 0.0);
    _RS = Matrix<double>(imax + 2, jmax + 2, 0.0);

    _EPST = Matrix<double>(imax + 2, jmax + 2, EPSTI);
    _K = Matrix<double>(imax + 2, jmax + 2, KI);
    _NUTURB = Matrix<double>(imax + 2, jmax + 2, NUTURBI);
    _NUEFF = Matrix<double>(imax + 2, jmax + 2, nu + NUTURBI);

    _PK = Matrix<double>(imax + 2, jmax + 2, 0.0);
    _NUSCALEDEPST = Matrix<double>(imax + 2, jmax + 2, nu + NUTURBI / sigma_epst);
    _NUSCALEDK = Matrix<double>(imax + 2, jmax + 2, nu + NUTURBI / sigma_k_keps);

    //std::unique_ptr<RANS> _method;

    if ((methods == "k_keps") || (methods == "k_omega")) {
        if (methods== "k_keps"){
            _method = std::make_unique<K_EPS>(imax, jmax,NUTURBI, EPSTI, KI,nu, dx, dy, gamma, C_mu, sigma_k_keps, sigma_epst,
                                              C_1epst, C_2epst);}
        if (methods =="k_omega"){
            _method = std::make_unique<K_Omega>(imax, jmax,NUTURBI, OMEGAI, KI,nu, dx, dy, gamma, sigma_k_omega, sigma_omega,
                                              alpha_k_omega, beta_k_omega);}
        if (!_method) {
            throw std::runtime_error("Turbulence model not initialized!");
        }

        //_calculate_nueffs = [this](const Grid &grid, double dt, const Matrix<double> &U, const Matrix<double> &V, Matrix<double> &NUEFF){
          //  this->_method -> calculate_nueffs(grid, dt, U, V, NUEFF);
        //};
        _final_nu = [](int i, int j, double& final_nu, double NUEFF){ final_nu = NUEFF;};
        _numax = [](double &numax,int i, int j, double NUEFF) { 
            numax = std::max(numax, NUEFF); 
            //std::cout << "numax = " << numax << ", NUEFF = " << NUEFF << '\n';
        };
    }
    else{
        _calculate_nueffs = [](const Grid &grid, double dt, const Matrix<double> &U, const Matrix<double> &V, Matrix<double> &NUEFF){
            // do nothing
        };
        _final_nu = [](int i, int j, double final_nu, double NUEFF){/*do nth*/};
        _numax = [](double &numax,int i, int j, double NUEFF) {/*do nth*/};
    }
}

void Fields::calculate_fluxes(const Grid &grid) {
    for (auto currentCell : grid.fluid_cells()) {
        const int i = currentCell->i();
        const int j = currentCell->j();

        double final_nu = _nu;
         
        _final_nu(i, j, final_nu, _NUEFF(i,j));    //warning: comment this for testing

        //std::cout <<   i << " , " << j << " final nu = " << final_nu << ", "  << _NUEFF(i,j) << '\n';
        //double final_nu = (_RANS_keps == "on") ? _NUEFF(i, j) : _nu; // check if RANS (k-epsilon)

        _F(i, j) = _U(i, j) +
                   _dt * (final_nu * Discretization::laplacian(_U, i, j) - Discretization::convection_u(_U, _V, i, j) + _gx);
        _G(i, j) = _V(i, j) +
                   _dt * (final_nu * Discretization::laplacian(_V, i, j) - Discretization::convection_v(_U, _V, i, j) + _gy);

        //std::cout << "flux = " << _F(i,j) <<  "nu = " << final_nu << '\n';
    }

    if (_energy_eq == "on") {
        for (auto currentCell : grid.fluid_cells()) {
            const int i = currentCell->i();
            const int j = currentCell->j();
            _F(i, j) = _F(i, j) - _beta * _dt * (Discretization::interpolate(_T, i, j, 1, 0) * _gx) - (_dt * _gx);
            _G(i, j) = _G(i, j) - _beta * _dt * (Discretization::interpolate(_T, i, j, 0, 1) * _gy) - (_dt * _gy);
        }
    }

    // exchange fluxes
    Communication::communicate(_F);
    Communication::communicate(_G);
}

void Fields::calculate_velocities(const Grid &grid) {
    for (auto currentCell : grid.fluid_cells()) {
        const int i = currentCell->i();
        const int j = currentCell->j();
        _U(i, j) = _F(i, j) - _dt / grid.dx() * (_P(i + 1, j) - _P(i, j));
        _V(i, j) = _G(i, j) - _dt / grid.dy() * (_P(i, j + 1) - _P(i, j));

        //std::cout << "U" << _U(i,j) << '\n';
    }
    
    // exchange velocities
    Communication::communicate(_U);
    Communication::communicate(_V);
}

void Fields::calculate_temperatures(const Grid &grid) {
    if (_energy_eq == "on") {
        // Matrix<double> T_curr = _T; // check to make sure this is a deep copy
        Matrix<double> T_curr(grid.size_x() + 2, grid.size_y() + 2, 0);
        for (auto i = 0; i < grid.size_x() + 2; i++) {
            for (auto j = 0; j < grid.size_y() + 2; j++) {
                T_curr(i, j) = _T(i, j);
            }
        }
        for (auto currentCell : grid.fluid_cells()) {
            const int i = currentCell->i();
            const int j = currentCell->j();
            _T(i, j) = _dt * (_alpha * Discretization::laplacian(T_curr, i, j) -
                              Discretization::convection_T(T_curr, _U, _V, i, j)) +
                       T_curr(i, j);
        }
    }

    // exchange temperature
    Communication::communicate(_T);
}

void Fields::calculate_rs(const Grid &grid) {
    for (auto currentCell : grid.fluid_cells()) {
        const int i = currentCell->i();
        const int j = currentCell->j();
        _RS(i, j) = 1 / _dt * ((_F(i, j) - _F(i - 1, j)) / grid.dx() + (_G(i, j) - _G(i, j - 1)) / grid.dy());
        //std::cout << "RS = " << _RS(i,j) << ", dt = " << _dt << '\n';
        //std::cout << "dt = " << _dt << '\n';
    }
}

double Fields::calculate_dt(const Grid &grid) {
    
    double umax = std::abs(_U(1, 1));
    double vmax = std::abs(_V(1, 1));
    double numax = _nu;
    for (auto currentCell : grid.fluid_cells()) {
        const int i = currentCell->i();
        const int j = currentCell->j();
        if (std::abs(_U(i, j)) > umax) {
            umax = std::abs(_U(i, j));
        }
        if (std::abs(_V(i, j)) > vmax) {
            vmax = std::abs(_V(i, j));
        }
        //if (_RANS_keps == "on") {
          //  numax = std::max(numax, _NUEFF(i, j)); // use maximum value for nu if RANS (k-epsilon)
        //}
        //if(_NUEFF(i,j) > 1e3){
            //std::cout << _NUEFF(i,j) << '\n';
        //}
        _numax(numax, i, j,  _NUEFF(i,j));
    }

    double cfl = std::min(grid.dx() / umax, grid.dy() / vmax);

    //numax = std::min(numax, 1.0);

    // add if case for _NUEFF (use maximum value between _nu and _NUEFF)
    double visc_diffusion = 1 / (2 * numax) * (1 / (1 / (grid.dx() * grid.dx()) + 1 / (grid.dy() * grid.dy())));
    //double visc_diffusion = 1 / (2 * _nu) * (1 / (1 / (grid.dx() * grid.dx()) + 1 / (grid.dy() * grid.dy())));
    double therm_diffusion = 1 / (2 * _alpha) * (1 / (1 / (grid.dx() * grid.dx()) + 1 / (grid.dy() * grid.dy())));

    double diff_constr = std::min(visc_diffusion, therm_diffusion);
    
    
    
    _dt = _tau * std::min(diff_constr, cfl);
    //std::cout << "numax = " << numax << '\n';
    //std::cout << "visc diffusion = " << visc_diffusion << " , thermal_diff =  " << therm_diffusion  << '\n';
    //std:: cout << "dt = " << _dt << '\n';
    // exchange global minimum dt
    double global_dt = Communication::reduce_min(_dt);

    return global_dt;
}

void Fields::calculate_nueffs(const Grid &grid) { // TODO: UPDATE k and epst
    if (_method){
        _method->calculate_nueffs(grid, _dt, _U, _V, _NUEFF);
    }
    //_calculate_nueffs(grid, _dt, _U, _V, _NUEFF);
}

double &Fields::p(int i, int j) { return _P(i, j); }
double &Fields::u(int i, int j) { return _U(i, j); }
double &Fields::v(int i, int j) { return _V(i, j); }
double &Fields::t(int i, int j) { return _T(i, j); }
double &Fields::f(int i, int j) { return _F(i, j); }
double &Fields::g(int i, int j) { return _G(i, j); }
double &Fields::rs(int i, int j) { return _RS(i, j); }
double &Fields::k(int i, int j) { return _K(i, j); }
double &Fields::epst(int i, int j) { return _EPST(i, j); }

Matrix<double> &Fields::p_matrix() { return _P; }

double Fields::dt() const { return _dt; }
std::string Fields::energy_eq() const { return _energy_eq; }
