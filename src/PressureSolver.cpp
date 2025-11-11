#include <cmath>
#include<iostream>

#include "Communication.hpp"
#include "PressureSolver.hpp"

SOR::SOR(double omega) : _omega(omega) {}

double SOR::solve(Fields &field, Grid &grid, const std::vector<std::unique_ptr<Boundary>> &boundaries) {

    double dx = grid.dx();
    double dy = grid.dy();

    double coeff = _omega / (2.0 * (1.0 / (dx * dx) + 1.0 / (dy * dy)));

    for (auto currentCell : grid.fluid_cells()) {
        int i = currentCell->i();
        int j = currentCell->j();

        field.p(i, j) = (1.0 - _omega) * field.p(i, j) +
                        coeff * (Discretization::sor_helper(field.p_matrix(), i, j) - field.rs(i, j));

        //std::cout << "pressure = " << field.p(i,j)  << '\n';

    }




    // exchange pressure
    Communication::communicate(field.p_matrix());

    double rloc = 0.0;

    for (auto currentCell : grid.fluid_cells()) {
        int i = currentCell->i();
        int j = currentCell->j();

        double val = Discretization::laplacian(field.p_matrix(), i, j) - field.rs(i, j);
        //std::cout << "check lap and rs" << Discretization::laplacian(field.p_matrix(), i, j) << ',' << field.rs(i, j) << '\n';
        if( Discretization::laplacian(field.p_matrix(), i, j)> 10){
            //std::cout << "laplacian P(i,j) = " << Discretization::laplacian(field.p_matrix(), i, j) << '\n';
            //std::cout << "U(i,j) = " << field.u(i,j) << '\n';
            //std::cout << "V(i,j) = " << field.v(i,j) << '\n';
        }
        
        rloc += (val * val);
    }

    // double process_res = 0.0;
    // {
    //     process_res = rloc / (grid.fluid_cells().size());
    //     process_res = std::sqrt(process_res);
    // }

    // calculate global residual
    double global_res = 0.0;
    double rglob = Communication::reduce_sum(rloc);
    //std:: cout << "rglob" << rglob << '\n';
    int grid_size = Communication::reduce_sum(grid.fluid_cells().size());

    global_res = rglob / (grid_size);
    global_res = std::sqrt(global_res);
    //std::cout << "global residual" << global_res << '\n';
    return global_res;
}
