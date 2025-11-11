#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>

#include "Enums.hpp"
#include "Grid.hpp"

Grid::Grid(std::string geom_name, Domain &domain) {

    _domain = domain;

    _cells = Matrix<Cell>(_domain.size_x + 2, _domain.size_y + 2);

    if (geom_name.compare("NONE")) {
        std::vector<std::vector<int>> geometry_data(_domain.domain_imax + 2,
                                                    std::vector<int>(_domain.domain_jmax + 2, 0));
        parse_geometry_file(geom_name, geometry_data);
        assign_cell_types(geometry_data);
    } else {
        build_lid_driven_cavity();
    }
}

void Grid::build_lid_driven_cavity() {
    std::vector<std::vector<int>> geometry_data(_domain.domain_imax + 2, std::vector<int>(_domain.domain_jmax + 2, 0));

    for (int i = 0; i < _domain.domain_imax + 2; ++i) {
        for (int j = 0; j < _domain.domain_jmax + 2; ++j) {
            // Bottom, left and right walls: no-slip
            if (i == 0 || j == 0 || i == _domain.domain_imax + 1) {
                geometry_data.at(i).at(j) = LidDrivenCavity::fixed_wall_id;
            }
            // Top wall: moving wall
            else if (j == _domain.domain_jmax + 1) {
                geometry_data.at(i).at(j) = LidDrivenCavity::moving_wall_id;
            }
        }
    }
    assign_cell_types(geometry_data);
}

void Grid::assign_cell_types(std::vector<std::vector<int>> &geometry_data) {

    int i = 0;
    int j = 0;

    for (int j_geom = _domain.jminb; j_geom < _domain.jmaxb; ++j_geom) {
        {
            i = 0;
        }
        for (int i_geom = _domain.iminb; i_geom < _domain.imaxb; ++i_geom) {

            // ghost exchange cells
            if (i_geom == _domain.iminb && i_geom != 0 && j_geom != 0 && j_geom != _domain.domain_jmax + 1) {
                _cells(i, j) = Cell(i, j, cell_type::GHOST);
                _ghost_cells.push_back(&_cells(i, j));
            } else if (i_geom == _domain.imaxb - 1 && i_geom != _domain.domain_imax + 1 && j_geom != 0 &&
                       j_geom != _domain.domain_jmax + 1) {
                _cells(i, j) = Cell(i, j, cell_type::GHOST);
                _ghost_cells.push_back(&_cells(i, j));
            } else if (j_geom == _domain.jminb && j_geom != 0 && i_geom != 0 && i_geom != _domain.domain_imax + 1) {
                _cells(i, j) = Cell(i, j, cell_type::GHOST);
                _ghost_cells.push_back(&_cells(i, j));
            } else if (j_geom == _domain.jmaxb - 1 && j_geom != _domain.domain_jmax + 1 && i_geom != 0 &&
                       i_geom != _domain.domain_imax + 1) {
                _cells(i, j) = Cell(i, j, cell_type::GHOST);
                _ghost_cells.push_back(&_cells(i, j));

                // assign other cell types
            } else if (geometry_data.at(i_geom).at(j_geom) == LidDrivenCavity::fluid_id ||
                       geometry_data.at(i_geom).at(j_geom) == GeometryFile::fluid_id) {
                _cells(i, j) = Cell(i, j, cell_type::FLUID);
                _fluid_cells.push_back(&_cells(i, j));
            } else if (geometry_data.at(i_geom).at(j_geom) == LidDrivenCavity::moving_wall_id ||
                       geometry_data.at(i_geom).at(j_geom) == GeometryFile::moving_wall_id) {
                _cells(i, j) = Cell(i, j, cell_type::MOVING_WALL, geometry_data.at(i_geom).at(j_geom));
                _moving_wall_cells.push_back(&_cells(i, j));
            } else if (geometry_data.at(i_geom).at(j_geom) == GeometryFile::inlet_id) {
                _cells(i, j) = Cell(i, j, cell_type::INLET, geometry_data.at(i_geom).at(j_geom));
                _inlet_cells.push_back(&_cells(i, j));
            } else if (geometry_data.at(i_geom).at(j_geom) == GeometryFile::outlet_id) {
                _cells(i, j) = Cell(i, j, cell_type::OUTLET, geometry_data.at(i_geom).at(j_geom));
                _outlet_cells.push_back(&_cells(i, j));
            } else {
                // Outer walls and inner obstacles
                _cells(i, j) = Cell(i, j, cell_type::FIXED_WALL, geometry_data.at(i_geom).at(j_geom));
                _fixed_wall_cells.push_back(&_cells(i, j));
            }

            ++i;
        }
        ++j;
    }

    // Corner cell neighbour assigment
    // Bottom-Left Corner
    i = 0;
    j = 0;
    _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
    _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
    if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::TOP);
    }
    if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::RIGHT);
    }
    // Top-Left Corner
    i = 0;
    j = _domain.size_y + 1;
    _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
    _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
    if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::BOTTOM);
    }
    if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::RIGHT);
    }

    // Top-Right Corner
    i = _domain.size_x + 1;
    j = Grid::_domain.size_y + 1;
    _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
    _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
    if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::BOTTOM);
    }
    if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::LEFT);
    }

    // Bottom-Right Corner
    i = Grid::_domain.size_x + 1;
    j = 0;
    _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
    _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
    if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::TOP);
    }
    if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
        _cells(i, j).add_border(border_position::LEFT);
    }
    // Bottom cells
    j = 0;
    for (int i = 1; i < _domain.size_x + 1; ++i) {
        _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
        _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
        _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
        if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::RIGHT);
        }
        if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::LEFT);
        }
        if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::TOP);
        }
    }

    // Top Cells
    j = Grid::_domain.size_y + 1;

    for (int i = 1; i < _domain.size_x + 1; ++i) {
        _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
        _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
        _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
        if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::RIGHT);
        }
        if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::LEFT);
        }
        if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::BOTTOM);
        }
    }

    // Left Cells
    i = 0;
    for (int j = 1; j < _domain.size_y + 1; ++j) {
        _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
        _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
        _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
        if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::RIGHT);
        }
        if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::BOTTOM);
        }
        if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::TOP);
        }
    }
    // Right Cells
    i = Grid::_domain.size_x + 1;
    for (int j = 1; j < _domain.size_y + 1; ++j) {
        _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
        _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);
        _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
        if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::LEFT);
        }
        if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::BOTTOM);
        }
        if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
            _cells(i, j).add_border(border_position::TOP);
        }
    }

    // Inner cells
    for (int i = 1; i < _domain.size_x + 1; ++i) {
        for (int j = 1; j < _domain.size_y + 1; ++j) {
            _cells(i, j).set_neighbour(&_cells(i + 1, j), border_position::RIGHT);
            _cells(i, j).set_neighbour(&_cells(i - 1, j), border_position::LEFT);
            _cells(i, j).set_neighbour(&_cells(i, j + 1), border_position::TOP);
            _cells(i, j).set_neighbour(&_cells(i, j - 1), border_position::BOTTOM);

            if (_cells(i, j).type() != cell_type::FLUID) {
                if (_cells(i, j).neighbour(border_position::LEFT)->type() == cell_type::FLUID) {
                    _cells(i, j).add_border(border_position::LEFT);
                }
                if (_cells(i, j).neighbour(border_position::RIGHT)->type() == cell_type::FLUID) {
                    _cells(i, j).add_border(border_position::RIGHT);
                }
                if (_cells(i, j).neighbour(border_position::BOTTOM)->type() == cell_type::FLUID) {
                    _cells(i, j).add_border(border_position::BOTTOM);
                }
                if (_cells(i, j).neighbour(border_position::TOP)->type() == cell_type::FLUID) {
                    _cells(i, j).add_border(border_position::TOP);
                }
            }
        }
    }
}

void Grid::parse_geometry_file(std::string filedoc, std::vector<std::vector<int>> &geometry_data) {

    int num_cells_in_x, num_cells_in_y, depth;

    std::ifstream infile(filedoc);
    std::stringstream ss;
    std::string inputLine = "";

    // First line : version
    getline(infile, inputLine);
    if (inputLine.compare("P2") != 0) {
        std::cerr << "First line of the PGM file should be P2" << std::endl;
    }

    // Second line : comment
    getline(infile, inputLine);

    // Continue with a stringstream
    ss << infile.rdbuf();
    // Third line : size
    ss >> num_cells_in_x >> num_cells_in_y;
    // Fourth line : depth
    ss >> depth;

    //std::cout << "Check 1" << '\n';
    geometry_data.clear();
    geometry_data.resize(num_cells_in_x,
                        std::vector<int>(num_cells_in_y));
    // Following lines : data (origin of x-y coordinate system in bottom-left corner)
    for (int y = num_cells_in_y - 1; y > -1; --y) {
        for (int x = 0; x < num_cells_in_x; ++x) {
            ss >> geometry_data[x][y];
            //std::cout << geometry_data[x][y] << '\n';
        }
    }

    //std::cout << "Check 2" << '\n';
    // scaling
    // warning: _domain.size_x
    if ((num_cells_in_x - 2) != _domain.size_x || (num_cells_in_y - 2) != _domain.size_y) {

        std::vector<std::vector<int>> scaled_data(
        _domain.imaxb,
        std::vector<int>(_domain.jmaxb)
        );

        //std::cout << "number of cell in x and y" << num_cells_in_x << "," << num_cells_in_y << '\n';
        //std::cout << "domain size" << _domain.size_x << "," << _domain.size_y << '\n';

        float x_scale = 1.0 * _domain.size_x / (num_cells_in_x - 2);
        float y_scale = 1.0 * _domain.size_y / (num_cells_in_y - 2);

        std::cout << "num cell in y " << num_cells_in_y - 2 << '\n';

        std::cout << x_scale << "," << y_scale << '\n';

        // internal cells
        for (int i_geom = 1; i_geom < num_cells_in_x - 1; i_geom++) {
            for (int j_geom = 1; j_geom < num_cells_in_y - 1; j_geom++) {
                int i_scaled_start = (i_geom - 1) * x_scale + 1;
                int j_scaled_start = (j_geom - 1) * y_scale + 1;

                for (int i_scaled = 0; i_scaled < x_scale; i_scaled++) {
                    for (int j_scaled = 0; j_scaled < y_scale; j_scaled++) {
                        scaled_data[i_scaled_start + i_scaled][j_scaled_start + j_scaled] =
                            geometry_data[i_geom][j_geom];
                    }
                }
            }
        }

        // horizontal boundaries
        for (int i_geom = 1; i_geom < num_cells_in_x - 1; i_geom++) {
            int i_scaled_start = (i_geom - 1) * x_scale + 1;

            for (int i_scaled = 0; i_scaled < x_scale; i_scaled++) {
                scaled_data[i_scaled_start + i_scaled][0] = geometry_data[i_geom][0];
                scaled_data[i_scaled_start + i_scaled][_domain.jmaxb - 1] = geometry_data[i_geom][num_cells_in_y - 1];
            }
        }

        // vertical boundaries
        for (int j_geom = 1; j_geom < num_cells_in_y - 1; j_geom++) {
            int j_scaled_start = (j_geom - 1) * y_scale + 1;

            for (int j_scaled = 0; j_scaled < y_scale; j_scaled++) {
                scaled_data[0][j_scaled_start + j_scaled] = geometry_data[0][j_geom];
                scaled_data[_domain.imaxb - 1][j_scaled_start + j_scaled] = geometry_data[num_cells_in_x - 1][j_geom];
            }
        }

        // corner cells
        scaled_data[0][0] = geometry_data[0][0];                                  // top left
        scaled_data[0][_domain.jmaxb - 1] = geometry_data[0][num_cells_in_y - 1]; // top right
        scaled_data[_domain.imaxb - 1][0] = geometry_data[num_cells_in_x - 1][0]; // bottom left
        scaled_data[_domain.imaxb - 1][_domain.jmaxb - 1] =
            geometry_data[num_cells_in_x - 1][num_cells_in_y - 1]; // bottom right

        geometry_data = std::move(scaled_data);
    }
    

    infile.close();
}

int Grid::size_x() const { return _domain.size_x; }
int Grid::size_y() const { return _domain.size_y; }

Cell Grid::cell(int i, int j) const { return _cells(i, j); }

double Grid::dx() const { return _domain.dx; }

double Grid::dy() const { return _domain.dy; }

const Domain &Grid::domain() const { return _domain; }

const std::vector<Cell *> &Grid::fluid_cells() const { return _fluid_cells; }

const std::vector<Cell *> &Grid::fixed_wall_cells() const { return _fixed_wall_cells; }

const std::vector<Cell *> &Grid::moving_wall_cells() const { return _moving_wall_cells; }

const std::vector<Cell *> &Grid::inlet_cells() const { return _inlet_cells; }

const std::vector<Cell *> &Grid::outlet_cells() const { return _outlet_cells; }
