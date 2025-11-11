#pragma once

// If no geometry file is provided in the input file, lid driven cavity case
// will run by default. In the Grid.cpp, geometry will be created following
// PGM convention, which is:
// 0: fluid, 3: fixed wall, 4: moving wall
namespace LidDrivenCavity {
const int fluid_id = 0;
const int fixed_wall_id = 4;
const int moving_wall_id = 8;
const double wall_velocity = 1.0;
} // namespace LidDrivenCavity

namespace GeometryFile {
const int fluid_id = 0;
const int inlet_id = 1;
const int outlet_id = 2;
const int adiabatic_wall_id = 3;
const int hot_wall_id = 4;
const int cold_wall_id = 5;
const int moving_wall_id = 8;
const double wall_velocity = 1.0;
const double UIN = 1.0;
const double VIN = 0.0;
const double POUT = 0.0;
} // namespace GeometryFile

enum class border_position {
    TOP,
    BOTTOM,
    LEFT,
    RIGHT,
};

enum class cell_type {
    FLUID,
    FIXED_WALL,
    MOVING_WALL,
    INLET,
    OUTLET,
    GHOST,
    DEFAULT,
};
