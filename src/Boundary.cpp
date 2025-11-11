#include "Boundary.hpp"
#include <iostream>

Boundary::Boundary(std::vector<Cell *> cells) : _cells(cells) {}

void Boundary::applyFlux(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            field.f(i, j) = field.u(i, j);
            field.g(i, j - 1) = field.v(i, j - 1);
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            field.f(i - 1, j) = field.u(i - 1, j);
            field.g(i, j - 1) = field.v(i, j - 1);
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            field.f(i, j) = field.u(i, j);
            field.g(i, j) = field.v(i, j);
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            field.f(i - 1, j) = field.u(i - 1, j);
            field.g(i, j) = field.v(i, j);
        } else if (currentCell->is_border(border_position::RIGHT)) {
            field.f(i, j) = field.u(i, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.f(i - 1, j) = field.u(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.g(i, j) = field.v(i, j);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.g(i, j - 1) = field.v(i, j - 1);
        }
    }
}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells) : Boundary(cells) {}

FixedWallBoundary::FixedWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_temperature)
    : Boundary(cells), _wall_temperature(wall_temperature) {}

void FixedWallBoundary::applyVelocity(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            field.u(i, j) = 0;
            field.u(i - 1, j) = -field.u(i - 1, j - 1);
            field.v(i, j - 1) = 0;
            field.v(i, j) = -field.v(i + 1, j);
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            field.u(i - 1, j) = 0;
            field.u(i, j) = field.u(i, j - 1);
            field.v(i, j - 1) = 0;
            field.v(i, j) = -field.v(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            field.u(i, j) = 0;
            field.u(i - 1, j) = -field.u(i - 1, j + 1);
            field.v(i, j) = 0;
            field.v(i, j - 1) = -field.v(i + 1, j - 1);
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            field.u(i - 1, j) = 0;
            field.u(i, j) = -field.u(i, j + 1);
            field.v(i, j) = 0;
            field.v(i, j - 1) = -field.v(i - 1, j - 1);
        } else if (currentCell->is_border(border_position::RIGHT)) {
            field.u(i, j) = 0;
            field.v(i, j) = -field.v(i + 1, j);
            field.v(i, j - 1) = -field.v(i + 1, j - 1);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.u(i - 1, j) = 0;
            field.v(i, j) = -field.v(i - 1, j);
            field.v(i, j - 1) = -field.v(i - 1, j - 1);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.u(i, j) = -field.u(i, j + 1);
            field.v(i, j) = 0;
            field.u(i - 1, j) = -field.u(i - 1, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.u(i, j) = -field.u(i, j - 1);
            field.v(i, j - 1) = 0;
            field.u(i - 1, j) = -field.u(i - 1, j - 1);
        }
    }
}

void FixedWallBoundary::applyPressure(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            field.p(i, j) = (field.p(i + 1, j) + field.p(i, j - 1)) / 2;
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            field.p(i, j) = (field.p(i - 1, j) + field.p(i, j - 1)) / 2;
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            field.p(i, j) = (field.p(i, j + 1) + field.p(i + 1, j)) / 2;
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            field.p(i, j) = (field.p(i - 1, j) + field.p(i, j + 1)) / 2;
        } else if (currentCell->is_border(border_position::RIGHT)) {
            field.p(i, j) = field.p(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.p(i, j) = field.p(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.p(i, j) = field.p(i, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.p(i, j) = field.p(i, j - 1);
        }
    }
}

void FixedWallBoundary::applyTemperature(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i + 1, j) + field.t(i, j - 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i, j - 1) + field.t(i + 1, j)) / 2;
            }
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i - 1, j) + field.t(i, j - 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i - 1, j) + field.t(i, j - 1)) / 2;
            }
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i, j + 1) + field.t(i + 1, j)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i, j + 1) + field.t(i + 1, j)) / 2;
            }
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i - 1, j) + field.t(i, j + 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i - 1, j) + field.t(i, j + 1)) / 2;
            }
        } else if (currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i + 1, j);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i + 1, j);
            }
        } else if (currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i - 1, j);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i - 1, j);
            }
        } else if (currentCell->is_border(border_position::TOP)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i, j + 1);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i, j + 1);
            }
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i, j - 1);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i, j - 1);
            }
        }
    }
}


void FixedWallBoundary::applyk(Fields &field){
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::RIGHT)) {
                field.k(i, j) = 0;
            } else if (currentCell->is_border(border_position::LEFT)) {
                field.k(i, j) = 0;
            } else if (currentCell->is_border(border_position::TOP)) {
                field.k(i, j) = 0;
            } else if (currentCell->is_border(border_position::BOTTOM)) {
                field.k(i, j) = 0;
            }
    }


}
void FixedWallBoundary::applyeps(Fields &field){

    
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            field.epst(i, j) = (field.epst(i + 1, j) + field.epst(i, j - 1)) / 2;
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            field.epst(i, j) = (field.epst(i - 1, j) + field.epst(i, j - 1)) / 2;
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            field.epst(i, j) = (field.epst(i, j + 1) + field.epst(i + 1, j)) / 2;
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            field.epst(i, j) = (field.epst(i - 1, j) + field.epst(i, j + 1)) / 2;
        } else if (currentCell->is_border(border_position::RIGHT)) {
            field.epst(i, j) = field.epst(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.epst(i, j) = field.epst(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.epst(i, j) = field.epst(i, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.epst(i, j) = field.epst(i, j - 1);
        }
    }
}


MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, double wall_velocity) : Boundary(cells) {
    _wall_velocity.insert(std::pair(LidDrivenCavity::moving_wall_id, wall_velocity));
}

MovingWallBoundary::MovingWallBoundary(std::vector<Cell *> cells, std::map<int, double> wall_velocity,
                                       std::map<int, double> wall_temperature)
    : Boundary(cells), _wall_velocity(wall_velocity), _wall_temperature(wall_temperature) {}

void MovingWallBoundary::applyVelocity(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::RIGHT)) {
            field.u(i, j) = 0;
            field.v(i, j) = 2 * _wall_velocity[LidDrivenCavity::moving_wall_id] - field.v(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.u(i - 1, j) = 0;
            field.v(i, j) = 2 * _wall_velocity[LidDrivenCavity::moving_wall_id] - field.v(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.u(i, j) = 2 * _wall_velocity[LidDrivenCavity::moving_wall_id] - field.u(i, j + 1);
            field.v(i, j) = 0;
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.u(i, j) = 2 * _wall_velocity[LidDrivenCavity::moving_wall_id] - field.u(i, j - 1);
            field.v(i, j - 1) = 0;
        }
    }
}

void MovingWallBoundary::applyPressure(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::RIGHT)) {
            field.p(i, j) = field.p(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.p(i, j) = field.p(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.p(i, j) = field.p(i, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.p(i, j) = field.p(i, j - 1);
        }
    }
}

InletBoundary::InletBoundary(std::vector<Cell *> cells, double UIN, double VIN, double KIN, double EPSIN) : Boundary(cells), _KIN(KIN), _EPSIN(EPSIN) {
    _UIN.insert(std::pair(GeometryFile::inlet_id, UIN)), _VIN.insert(std::pair(GeometryFile::inlet_id, VIN));
}

InletBoundary::InletBoundary(std::vector<Cell *> cells, std::map<int, double> UIN, std::map<int, double> VIN,
                             std::map<int, double> wall_temperature)
    : Boundary(cells), _UIN(UIN), _VIN(VIN), _wall_temperature(wall_temperature) {}

void InletBoundary::applyVelocity(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::RIGHT)) {
            field.u(i, j) = _UIN[GeometryFile::inlet_id];
            field.v(i, j) = 2 * _VIN[GeometryFile::inlet_id] - field.v(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.u(i - 1, j) = _UIN[GeometryFile::inlet_id];
            field.v(i, j) = 2 * _VIN[GeometryFile::inlet_id] - field.v(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.u(i, j) = 2 * _UIN[GeometryFile::inlet_id] - field.u(i, j + 1);
            field.v(i, j) = _VIN[GeometryFile::inlet_id];
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.u(i, j) = 2 * _UIN[GeometryFile::inlet_id] - field.u(i, j - 1);
            field.v(i, j - 1) = _VIN[GeometryFile::inlet_id];
        }
    }
}

void InletBoundary::applyPressure(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::RIGHT)) {
            field.p(i, j) = field.p(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.p(i, j) = field.p(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.p(i, j) = field.p(i, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.p(i, j) = field.p(i, j - 1);
        }
    }
}

void InletBoundary::applyk(Fields &field){
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        field.k(i,j) = _KIN;
    }
}
void InletBoundary::applyeps(Fields &field){
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        field.epst(i,j) = _EPSIN;
    }

}

void InletBoundary::applyTemperature(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i + 1, j) + field.t(i, j - 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i, j - 1) + field.t(i + 1, j)) / 2;
            }
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i - 1, j) + field.t(i, j - 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i - 1, j) + field.t(i, j - 1)) / 2;
            }
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i, j + 1) + field.t(i + 1, j)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i, j + 1) + field.t(i + 1, j)) / 2;
            }
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i - 1, j) + field.t(i, j + 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i - 1, j) + field.t(i, j + 1)) / 2;
            }
        } else if (currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i + 1, j);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i + 1, j);
            }
        } else if (currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i - 1, j);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i - 1, j);
            }
        } else if (currentCell->is_border(border_position::TOP)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i, j + 1);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i, j + 1);
            }
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i, j - 1);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i, j - 1);
            }
        }
    }
}

OutletBoundary::OutletBoundary(std::vector<Cell *> cells, double POUT) : Boundary(cells) {
    _POUT.insert(std::pair(GeometryFile::outlet_id, POUT));
}

OutletBoundary::OutletBoundary(std::vector<Cell *> cells, std::map<int, double> POUT,
                               std::map<int, double> wall_temperature)
    : Boundary(cells), _POUT(POUT), _wall_temperature(wall_temperature) {}

void OutletBoundary::applyVelocity(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::RIGHT)) {
            field.u(i, j) = field.u(i + 1, j);
            field.v(i, j) = field.v(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.u(i, j) = field.u(i - 1, j);
            field.v(i, j) = field.v(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.u(i, j) = field.u(i, j + 1);
            field.v(i, j) = field.v(i, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.u(i, j) = field.u(i, j - 1);
            field.v(i, j) = field.v(i, j - 1);
        }
    }
}

void OutletBoundary::applyPressure(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::RIGHT)) {
            field.p(i, j) = 2 * _POUT[GeometryFile::outlet_id] - field.p(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.p(i, j) = 2 * _POUT[GeometryFile::outlet_id] - field.p(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.p(i, j) = 2 * _POUT[GeometryFile::outlet_id] - field.p(i, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.p(i, j) = 2 * _POUT[GeometryFile::outlet_id] - field.p(i, j - 1);
        }
    }
}

void OutletBoundary::applyTemperature(Fields &field) {
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i + 1, j) + field.t(i, j - 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i, j - 1) + field.t(i + 1, j)) / 2;
            }
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i - 1, j) + field.t(i, j - 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i - 1, j) + field.t(i, j - 1)) / 2;
            }
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i, j + 1) + field.t(i + 1, j)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i, j + 1) + field.t(i + 1, j)) / 2;
            }
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = (field.t(i - 1, j) + field.t(i, j + 1)) / 2;
            } else {
                field.t(i, j) =
                    2 * _wall_temperature[currentCell->wall_id()] - (field.t(i - 1, j) + field.t(i, j + 1)) / 2;
            }
        } else if (currentCell->is_border(border_position::RIGHT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i + 1, j);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i + 1, j);
            }
        } else if (currentCell->is_border(border_position::LEFT)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i - 1, j);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i - 1, j);
            }
        } else if (currentCell->is_border(border_position::TOP)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i, j + 1);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i, j + 1);
            }
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            if (currentCell->wall_id() == GeometryFile::adiabatic_wall_id) {
                field.t(i, j) = field.t(i, j - 1);
            } else {
                field.t(i, j) = 2 * _wall_temperature[currentCell->wall_id()] - field.t(i, j - 1);
            }
        }
    }
}

void OutletBoundary::applyk(Fields &field){
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            field.k(i, j) = (field.k(i + 1, j) + field.k(i, j - 1)) / 2;
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            field.k(i, j) = (field.k(i - 1, j) + field.k(i, j - 1)) / 2;
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            field.k(i, j) = (field.k(i, j + 1) + field.k(i + 1, j)) / 2;
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            field.k(i, j) = (field.k(i - 1, j) + field.k(i, j + 1)) / 2;
        } else if (currentCell->is_border(border_position::RIGHT)) {
            field.k(i, j) = field.k(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.k(i, j) = field.k(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.k(i, j) = field.k(i, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.k(i, j) = field.k(i, j - 1);
        }
    }


}
void OutletBoundary::applyeps(Fields &field){  
    for (auto &currentCell : _cells) {
        int i = currentCell->i();
        int j = currentCell->j();
        if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::RIGHT)) {
            field.epst(i, j) = (field.epst(i + 1, j) + field.epst(i, j - 1)) / 2;
        } else if (currentCell->is_border(border_position::BOTTOM) && currentCell->is_border(border_position::LEFT)) {
            field.epst(i, j) = (field.epst(i - 1, j) + field.epst(i, j - 1)) / 2;
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::RIGHT)) {
            field.epst(i, j) = (field.epst(i, j + 1) + field.epst(i + 1, j)) / 2;
        } else if (currentCell->is_border(border_position::TOP) && currentCell->is_border(border_position::LEFT)) {
            field.epst(i, j) = (field.epst(i - 1, j) + field.epst(i, j + 1)) / 2;
        } else if (currentCell->is_border(border_position::RIGHT)) {
            field.epst(i, j) = field.epst(i + 1, j);
        } else if (currentCell->is_border(border_position::LEFT)) {
            field.epst(i, j) = field.epst(i - 1, j);
        } else if (currentCell->is_border(border_position::TOP)) {
            field.epst(i, j) = field.epst(i, j + 1);
        } else if (currentCell->is_border(border_position::BOTTOM)) {
            field.epst(i, j) = field.epst(i, j - 1);
        }
    }
}