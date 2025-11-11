#pragma once

#include "Datastructures.hpp"
#include "Discretization.hpp"
#include "RANS.hpp"
#include "Grid.hpp"
#include <functional>


/**
 * @brief Class of container and modifier for the physical fields
 *
 */
class Fields {
  public:
    Fields() = default;

    /**
     * @brief Constructor for the fields
     *
     * @param[in] kinematic viscosity
     * @param[in] thermal diffusivity
     * @param[in] thermal expansion coefficient
     * @param[in] initial timestep size
     * @param[in] adaptive timestep coefficient
     * @param[in] number of cells in x direction
     * @param[in] number of cells in y direction
     * @param[in] initial x-velocity
     * @param[in] initial y-velocity
     * @param[in] initial pressure
     * @param[in] thermal case
     * @param[in] RANS case (k-epsilon)
     * @param[in] initial turbulence viscosity
     * @param[in] initial turbulence dissipation
     * @param[in] initial turbulence kinetic energy
     * @param[in] initial turbulent viscosity constant
     * @param[in] initial turbulent Prandtl number for k (k-epsilon)
     * @param[in] initial turbulent Prandtl number for epst
     * @param[in] initial production term coefficient
     * @param[in] initial initial turbulence kinetic energy
     *
     */
    Fields(double nu, double alpha, double beta, double dt, double dx, double dy, double gamma, double tau, int imax, int jmax, double UI, double VI,
               double PI, double TI, double gx, double gy, std::string energy_eq, double NUTURBI, double EPSTI, double KI,
               double C_mu, double sigma_k_keps, double sigma_epst, double C_1epst, double C_2epst, std::string methods,
               double OMEGAI,double sigma_k_omega, double sigma_omega, double alpha_k_omega, double beta_k_omega);

    /**
     * @brief Calculates the convective and diffusive fluxes in x and y
     * direction based on explicit discretization of the momentum equations
     *
     * @param[in] grid in which the fluxes are calculated
     *
     */
    void calculate_fluxes(const Grid &grid);

    /**
     * @brief Right hand side calculations using the fluxes for the pressure
     * Poisson equation
     *
     * @param[in] grid in which the calculations are done
     *
     */
    void calculate_rs(const Grid &grid);

    /**
     * @brief Velocity calculation using pressure values
     *
     * @param[in] grid in which the calculations are done
     *
     */
    void calculate_velocities(const Grid &grid);

    /**
     * @brief Temperature calculation using temperature values
     *
     * @param[in] grid in which the calculations are done
     *
     */
    void calculate_temperatures(const Grid &grid);

    /**
     * @brief Adaptive step size calculation using x-velocity condition,
     * y-velocity condition and CFL condition
     *
     * @param[in] grid in which the calculations are done
     *
     */
    double calculate_dt(const Grid &grid);

    /**
     * @brief Calculate effective visosity for RANS
     *
     * @param[in] grid in which the calculations are done
     *
     */
    void calculate_nueffs(const Grid &grid);

    /// x-velocity index based access and modify
    double &u(int i, int j);

    /// y-velocity index based access and modify
    double &v(int i, int j);

    /// pressure index based access and modify
    double &p(int i, int j);

    /// temperature index based access and modify
    double &t(int i, int j);

    /// RHS index based access and modify
    double &rs(int i, int j);

    /// x-momentum flux index based access and modify
    double &f(int i, int j);

    /// y-momentum flux index based access and modify
    double &g(int i, int j);

    /// get timestep size
    double dt() const;

    /// thermal case
    std::string energy_eq() const;

    /// RANS (k-epsilon) case


    /// pressure matrix access and modify
    Matrix<double> &p_matrix();

    /// turbulence dissipation index based access and modify
    double &epst(int i, int j);

    /// turbulence kinetic energy index based access and modify
    double &k(int i, int j);

    /// turbulent viscosity index based access and modify
    double &nuturb(int i, int j);

    /// effective viscosity index based access and modify
    double &nueff(int i, int j);

    /// production term index based access and modify
    double &pk(int i, int j);

    /// scaled viscosity epst index based access and modify
    double &nuscaledepst(int i, int j);

    /// scaled viscosity k index based access and modify
    double &nuscaledk(int i, int j);

  private:
    friend class Case;
    /// x-velocity matrix
    Matrix<double> _U;
    /// y-velocity matrix
    Matrix<double> _V;
    /// pressure matrix
    Matrix<double> _P;
    /// temperature matrix
    Matrix<double> _T;
    /// x-momentum flux matrix
    Matrix<double> _F;
    /// y-momentum flux matrix
    Matrix<double> _G;
    /// right hand side matrix
    Matrix<double> _RS;
    /// turbulence dissipation
    Matrix<double> _EPST;
    /// turbulence kinetic energy
    Matrix<double> _K;
    /// turbulent viscosity matrix
    Matrix<double> _NUTURB;
    /// effective viscosity matrix
    Matrix<double> _NUEFF;
    /// production term
    Matrix<double> _PK;
    /// scaled viscosity EPST
    Matrix<double> _NUSCALEDEPST;
    /// scaled viscosity K
    Matrix<double> _NUSCALEDK;

    /// kinematic viscosity
    double _nu;
    /// thermal diffusivity
    double _alpha;
    /// thermal expansion coefficient
    double _beta;
    /// gravitional acceleration in x direction
    double _gx{0.0};
    /// gravitional acceleration in y direction
    double _gy{0.0};
    /// timestep size
    double _dt;
    /// thermal case
    std::string _energy_eq;
    /// adaptive timestep coefficient
    double _tau;
    /// turbulence case (k-epsilon)

    /// turbulent viscosity constant
    double _C_mu;
    /// turbulent Prandtl number for k (k-epsilon)
    double _sigma_k_keps;
    /// turbulent Prandtl number for epst
    double _sigma_epst;
    /// production term coefficient
    double _C_1epst;
    /// destruction term coefficient
    double _C_2epst;

    double _OMEGAI;

    double _sigma_k_omega;

    double _sigma_omega;

    double _alpha_k_omega;

    double _beta_k_omega;

    std::unique_ptr<RANS> _method;
    std::function<void(const Grid&, double, const Matrix<double>&, const Matrix<double>&, Matrix<double>&)> _calculate_nueffs;
    std::function<void(int i, int j, double& final_nu, double NUEFF)> _final_nu;
    std::function<void(double &numax, int i, int j, double NUEFF)> _numax;
};

