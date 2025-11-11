#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <mpi.h>
#include <vector>
#include <cmath>

namespace filesystem = std::filesystem;

#include <vtkCellData.h>
#include <vtkDoubleArray.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkSmartPointer.h>
#include <vtkStructuredGrid.h>
#include <vtkStructuredGridWriter.h>
#include <vtkTuple.h>
#include <iostream>
#include <cmath>

#include "Case.hpp"
#include "Communication.hpp"
#include "Enums.hpp"

Case::Case(std::string file_name, int argn, char **args) {
    // Read input parameters
    const int MAX_LINE_LENGTH = 1024;
    std::ifstream file(file_name);
    double nu{};      /* viscosity   */
    double UI{};      /* velocity x-direction */
    double VI{};      /* velocity y-direction */
    double PI{};      /* pressure */
    double GX{};      /* gravitation x-direction */
    double GY{};      /* gravitation y-direction */
    double xlength{}; /* length of the domain x-dir.*/
    double ylength{}; /* length of the domain y-dir.*/
    double dt{};      /* time step */
    int imax{};       /* number of cells x-direction*/
    int jmax{};       /* number of cells y-direction*/
    double gamma{};   /* uppwind differencing factor*/
    double omg{};     /* relaxation factor */
    double tau{};     /* safety factor for time step*/
    int itermax{};    /* max. number of iterations for pressure per time step */
    double eps{};     /* accuracy bound for pressure*/

    double UIN{};    /* inlet velocity x-direction */
    double VIN{};    /* inlet velocity y-direction */
    int num_walls{}; /* wall clusters */
    double POUT{};   /* outlet pressure */

    double TI{};    /* initial temperature */
    double alpha{}; /* thermal diffusivity */
    double beta{};  /* co-efficient of thermal expansion */
    double T_a{};   /* adiabatic wall (3)*/
    double T_h{};   /* hot wall (4)*/
    double T_c{};   /* cold wall (5)*/

    std::string energy_eq{}; /* energy equation */

    int iproc{1}; /* number of x-processes*/
    int jproc{1}; /* number of y-processes*/

    //std::string RANS_keps{}; /* RANS (k-eps) case */
    std::string methods{};

    double char_L{}; /* characteristic length (for airfoil: 5% to 10% of chord)*/ 
    double turb_I{}; /* turbulence intensity (0.01-0.05)*/ 
    double EPSTI{}; /* initial turbulence dissipation */
    double KI{}; /* initial turbulence kinetic energy*/
    double NUTURBI{}; /* initial turbulence viscosity*/
    double OMEGAI{};

    double C_mu{0.09}; /* turbulent viscosity constant */

    double sigma_k_keps{1.00}; /* turbulent Prandtl number for k (k-epsilon) */
    double sigma_epst{1.30}; /* turbulent Prandtl number for epst */
    double C_1epst{1.44}; /* production term coefficient */
    double C_2epst{1.92}; /* destruction term coefficient */
    double sigma_k_omega{2.0};
    double sigma_omega{2.0};
    double alpha_k_omega{0.52};
    double beta_k_omega{0.072};


    if (file.is_open()) {

        std::string var;
        while (!file.eof() && file.good()) {
            file >> var;
            if (var[0] == '#') { /* ignore comment line*/
                file.ignore(MAX_LINE_LENGTH, '\n');
            } else {
                if (var == "xlength") file >> xlength;
                if (var == "ylength") file >> ylength;
                if (var == "nu") file >> nu;
                if (var == "t_end") file >> _t_end;
                if (var == "dt") file >> dt;
                if (var == "omg") file >> omg;
                if (var == "eps") file >> eps;
                if (var == "tau") file >> tau;
                if (var == "gamma") file >> gamma;
                if (var == "dt_value") file >> _output_freq;
                if (var == "UI") file >> UI;
                if (var == "VI") file >> VI;
                if (var == "GX") file >> GX;
                if (var == "GY") file >> GY;
                if (var == "PI") file >> PI;
                if (var == "itermax") file >> itermax;
                if (var == "imax") file >> imax;
                if (var == "jmax") file >> jmax;
                if (var == "UIN") file >> UIN;
                if (var == "VIN") file >> VIN;
                if (var == "num_of_walls") file >> num_walls;
                if (var == "TI") file >> TI;
                if (var == "alpha") file >> alpha;
                if (var == "beta") file >> beta;
                if (var == "wall_temp_3") file >> T_a;
                if (var == "wall_temp_4") file >> T_h;
                if (var == "wall_temp_5") file >> T_c;
                if (var == "geo_file") file >> _geom_name;
                if (var == "energy_eq") file >> energy_eq;
                if (var == "iproc") file >> iproc;
                if (var == "jproc") file >> jproc;

           //     if (var == "RANS_keps") file >> RANS_keps;
                if (var == "methods") file >> methods;// k_omega, k_keps
                if (var == "char_L") file >> char_L; //  maybe can read pgb file to calculate this if have time
                if (var == "turb_I") file >> turb_I;


                if (var == "sigma_k_keps") file >> sigma_k_keps;
                if (var == "sigma_epst") file >> sigma_epst;
                if (var == "C_mu") file >> C_mu;
                if (var == "C_1epst") file >> C_1epst;
                if (var == "C_2epst") file >> C_2epst;
                if (var == "sigma_k_omega") file >> sigma_k_omega;
                if (var == "sigma_omega") file >> sigma_omega;

                if (var == "alpha_k_omega") file >> alpha_k_omega;
                if (var == "beta_k_omega") file >> beta_k_omega;


                // if (var == "sigma_k_keps") file >> sigma_k_keps;
                // if (var == "sigma_epst") file >> sigma_epst;
                // if (var == "C_1epst") file >> C_1epst;
                // if (var == "C_2epst") file >> C_2epst;
            }
        }
    }
    file.close();

    std::map<int, double> wall_vel;
    if (_geom_name.compare("NONE") == 0) {
        wall_vel.insert(std::pair<int, double>(LidDrivenCavity::moving_wall_id, LidDrivenCavity::wall_velocity));
    }

    std::map<int, double> T_map;
    if (energy_eq == "on") {
        T_map.insert(std::pair<int, double>(GeometryFile::adiabatic_wall_id, T_a));
        T_map.insert(std::pair<int, double>(GeometryFile::hot_wall_id, T_h));
        T_map.insert(std::pair<int, double>(GeometryFile::cold_wall_id, T_c));
    }

    // Set file names for geometry file and output directory
    set_file_names(file_name);


    // calculate EPSTI and KI
    if (methods == "k_keps"){
        KI = 1.5 * (UI * turb_I) * (UI * turb_I); //  for airfoil, U_ref is UI
        EPSTI = std::pow(C_mu, 0.75) * std::pow(KI, 1.5) / char_L; //epsilon_in
        NUTURBI = (C_mu * KI * KI) / EPSTI;  // will be different for RANS_komega
    }

    if (methods == "k_omega"){
        KI = 1.5 * (UI * turb_I) * (UI * turb_I); //  for airfoil, U_ref is UI
        OMEGAI =  std::sqrt(KI) / (std::pow(0.09, 0.25)*char_L); //omega_in 
        NUTURBI = KI / OMEGAI;  // will be different for RANS_komega
    }



    // initialize communication
    Communication::init_parallel(argn, args);

    int size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Check for invalid process inputs
    int total_proc = iproc * jproc;

    if (total_proc < 1) {
        std::cerr << "Error: Invalid process values.\n";
        std::exit(EXIT_FAILURE);
    }

    if (rank == 0 && total_proc != size) {
        std::cerr << "Error: Input processors and communicator processors do not match.\n";
        std::exit(EXIT_FAILURE);
    }

    // Save iproc and jproc to communication
    Communication::iproc = iproc;
    Communication::jproc = jproc;

    // Build up the domain
    Domain domain;
    domain.dx = xlength / static_cast<double>(imax);
    domain.dy = ylength / static_cast<double>(jmax);
    domain.domain_imax = imax;
    domain.domain_jmax = jmax;

    build_domain(domain, imax, jmax, iproc, jproc);

    // Check for clashing RANS and energy case (not implemented)
    if (methods== "k_keps" || methods== "k_omega") {
        if (energy_eq == "on") {
            std::cerr << "Error: Both RANS and energy_eq are set to 'on'. Only one may be enabled." << std::endl;
            exit(EXIT_FAILURE);
        }
    }


    _grid = Grid(_geom_name, domain);
    _discretization = Discretization(domain.dx, domain.dy, gamma);
    _field = Fields(nu, alpha, beta, dt, _discretization.get_dx(), _discretization.get_dy(), _discretization.get_gamma(),
                    tau, _grid.domain().size_x, _grid.domain().size_y, UI, VI, PI, TI, GX, GY,
                    energy_eq,  NUTURBI, EPSTI, KI, C_mu, sigma_k_keps, sigma_epst, C_1epst, C_2epst, methods,
                    OMEGAI, sigma_k_omega,  sigma_omega,  alpha_k_omega,  beta_k_omega);
    _pressure_solver = std::make_unique<SOR>(omg);
    _max_iter = itermax;
    _tolerance = eps;

    // Construct boundaries
    if (!_grid.moving_wall_cells().empty()) {
        _boundaries.push_back(
            std::make_unique<MovingWallBoundary>(_grid.moving_wall_cells(), LidDrivenCavity::wall_velocity));
    }
    if (!_grid.fixed_wall_cells().empty()) {
        if (_field.energy_eq() == "on") {
            _boundaries.push_back(std::make_unique<FixedWallBoundary>(_grid.fixed_wall_cells(), T_map));
        } else {
            _boundaries.push_back(std::make_unique<FixedWallBoundary>(_grid.fixed_wall_cells()));
        }
    }
    if (!_grid.inlet_cells().empty()) {
        _boundaries.push_back(
            std::make_unique<InletBoundary>(_grid.inlet_cells(), GeometryFile::UIN, GeometryFile::VIN, KI, EPSTI));
    }
    if (!_grid.outlet_cells().empty()) {
        _boundaries.push_back(std::make_unique<OutletBoundary>(_grid.outlet_cells(), GeometryFile::POUT));
    }
}

void Case::set_file_names(std::string file_name) {
    std::string temp_dir;
    bool case_name_flag = true;
    bool prefix_flag = false;

    for (int i = file_name.size() - 1; i > -1; --i) {
        if (file_name[i] == '/') {
            case_name_flag = false;
            prefix_flag = true;
        }
        if (case_name_flag) {
            _case_name.push_back(file_name[i]);
        }
        if (prefix_flag) {
            _prefix.push_back(file_name[i]);
        }
    }

    for (int i = file_name.size() - _case_name.size() - 1; i > -1; --i) {
        temp_dir.push_back(file_name[i]);
    }

    std::reverse(_case_name.begin(), _case_name.end());
    std::reverse(_prefix.begin(), _prefix.end());
    std::reverse(temp_dir.begin(), temp_dir.end());

    _case_name.erase(_case_name.size() - 4);
    _dict_name = temp_dir;
    _dict_name.append(_case_name);
    _dict_name.append("_Output");

    if (_geom_name.compare("NONE") != 0) {
        _geom_name = _prefix + _geom_name;
    }

    // Create output directory
    filesystem::path folder(_dict_name);
    try {
        filesystem::create_directory(folder);
    } catch (const std::exception &e) {
        std::cerr << "Output directory could not be created." << std::endl;
        std::cerr << "Make sure that you have write permissions to the "
                     "corresponding location"
                  << std::endl;
    }
}

/**
 * This function is the main simulation loop. In the simulation loop, following steps are required
 * - Calculate and apply velocity boundary conditions for all the boundaries in _boundaries container
 *   using applyVelocity() member function of Boundary class
 * - Calculate fluxes (F and G) using calculate_fluxes() member function of Fields class.
 *   Flux consists of diffusion and convection part, which are located in Discretization class
 * - Apply Flux boundary conditions using applyFlux()
 * - Calculate right-hand-side of PPE using calculate_rs() member function of Fields class
 * - Iterate the pressure poisson equation until the residual becomes smaller than the desired tolerance
 *   or the maximum number of the iterations are performed using solve() member function of PressureSolver
 * - Update pressure boundary conditions after each iteration of the SOR solver
 * - Calculate the velocities u and v using calculate_velocities() member function of Fields class
 * - calculate the maximal timestep size for the next iteration using calculate_dt() member function of Fields class
 * - Write vtk files using output_vtk() function
 *
 * Please note that some classes such as PressureSolver, Boundary are abstract classes which means they only provide the
 * interface and/or common functions. You need to define functions with individual functionalities in inherited
 * classes such as MovingWallBoundary class.
 *
 * For information about the classes and functions, you can check the header files.
 */
void Case::showProgressBar(int width, float progress) {
    std::cout << "[";
    int pos = width * progress;
    for (int i = 0; i < width; ++i) {
        if (i < pos)
            std::cout << "=";
        else if (i == pos)
            std::cout << ">";
        else
            std::cout << " ";
    }
    std::cout << "] " << int(progress * 100.0) << " %\r";
    std::cout.flush();
}

void Case::output_txt(std::vector<std::vector<double>> data, std::string foldername, std::string filename) {
    std::filesystem::path p(foldername);
    std::filesystem::path fp = p / filename;

    if (!std::filesystem::exists(p)) {
        if (!std::filesystem::create_directory(p)) {
            throw std::runtime_error("Error creating directory ");
        };
    }
    std::ofstream outfile(fp);
    if (outfile.is_open()) {
        outfile << "time" << " " << "residual" << "#_of_iteration" << "\n";
        for (size_t i = 0; i < data[0].size(); i++) {

            outfile << data[0][i] << " " << data[1][i] << " " << data[2][i];

            outfile << "\n";
        }
        outfile.close();
    } else {
        throw std::runtime_error("Error opening file ");
    }
}

void Case::simulate(bool output) {
    const int barWidth = 50;
    double t = 0.0;
    double dt = _field.dt();
    int timestep = 0;
    double output_counter = 0.0;
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    // save the residual during simulation process

    output_vtk(timestep, rank);

    std::vector<double> residual;
    std::vector<double> time;
    std::vector<double> iteration;
    // define lambda function record to track simulation data if output = true,
    // and avoid branching
    std::function<void(double, double, int)> record_data;


    if (rank == 0 && output) {
        record_data = [&](double res, double current_time, int iter) {
            residual.push_back(res);
            time.push_back(current_time);
            iteration.push_back(iter);
        };
    } else {
        record_data = [](double, double, int) {
            // do nothing
        };
    }


    double start_time = MPI_Wtime();

    while (t < _t_end) {
        
        _field.calculate_nueffs(_grid);

        dt = _field.calculate_dt(_grid);
        for (auto &bdrs : _boundaries) {
            bdrs->applyVelocity(_field);
            bdrs->applyeps(_field);
            bdrs->applyk(_field);
            //bdrs->applyTemperature(_field);
        }

        //_field.calculate_temperatures(_grid);

        _field.calculate_fluxes(_grid);
        for (auto &bdrs : _boundaries) {
            bdrs->applyFlux(_field);
        }
        _field.calculate_rs(_grid);
        // solve PPE
        int iter = 0;
        double res = 1e10;
        while (iter < _max_iter && res > _tolerance) {
            res = _pressure_solver->solve(_field, _grid, _boundaries);
            //std::cout << "residual = " << res << '\n';
            for (auto &bdrs : _boundaries) {
                bdrs->applyPressure(_field);
            }
            iter += 1;
        }
        _field.calculate_velocities(_grid);

        t += dt;
        //std::cout << "t = " << t << '\n';
        timestep += 1;

        // only master rank prints

        if (rank == 0) {
            record_data(res, t, iter);
            float progress = t / _t_end;
            showProgressBar(barWidth, progress);
        }
        if(timestep % 100 ==0){
            output_vtk(timestep, rank);}

    }

    double end_time = MPI_Wtime();
    double elapsed = end_time - start_time;
    if (rank==0){
        std::cout<<"\n";
        std::cout<<"Total runtime:" << elapsed << "seconds"<< std::endl;
    }
    
    output_vtk(timestep, rank);

    if (rank == 0 && output) {
        std::vector<std::vector<double>> output_data;
        output_data.push_back(time);
        output_data.push_back(residual);
        output_data.push_back(iteration);
        output_txt(output_data);
    }

    // finalize communication
    Communication::finalize();
}

void Case::output_vtk(int timestep, int my_rank) {
    // Create a new structured grid
    vtkSmartPointer<vtkStructuredGrid> structuredGrid = vtkSmartPointer<vtkStructuredGrid>::New();

    // Create grid
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();

    double dx = _grid.dx();
    double dy = _grid.dy();

    double x = _grid.domain().iminb * dx;
    double y = _grid.domain().jminb * dy;

    { y += dy; }
    { x += dx; }

    double z = 0;
    for (int col = 0; col < _grid.domain().size_y + 1; col++) {
        x = _grid.domain().iminb * dx;
        { x += dx; }
        for (int row = 0; row < _grid.domain().size_x + 1; row++) {
            points->InsertNextPoint(x, y, z);
            x += dx;
        }
        y += dy;
    }

    // Specify the dimensions of the grid
    structuredGrid->SetDimensions(_grid.domain().size_x + 1, _grid.domain().size_y + 1, 1);
    structuredGrid->SetPoints(points);

    // Pressure Array
    vtkSmartPointer<vtkDoubleArray> Pressure = vtkSmartPointer<vtkDoubleArray>::New();
    Pressure->SetName("pressure");
    Pressure->SetNumberOfComponents(1);

    // Velocity Array for cell data
    vtkSmartPointer<vtkDoubleArray> Velocity = vtkSmartPointer<vtkDoubleArray>::New();
    Velocity->SetName("velocity");
    Velocity->SetNumberOfComponents(3);

    // Temperature Array
    vtkSmartPointer<vtkDoubleArray> Temperature = vtkSmartPointer<vtkDoubleArray>::New();
    Temperature->SetName("temperature");
    Temperature->SetNumberOfComponents(1);

    // Temp Velocity
    float vel[3];
    vel[2] = 0; // Set z component to 0

    // Print pressure, velocity and temperature from bottom to top
    for (int j = 1; j < _grid.domain().size_y + 1; j++) {
        for (int i = 1; i < _grid.domain().size_x + 1; i++) {
            double pressure = _field.p(i, j);
            Pressure->InsertNextTuple(&pressure);
            vel[0] = (_field.u(i - 1, j) + _field.u(i, j)) * 0.5;
            vel[1] = (_field.v(i, j - 1) + _field.v(i, j)) * 0.5;
            Velocity->InsertNextTuple(vel);
            double temperature = _field.t(i, j);
            Temperature->InsertNextTuple(&temperature);
        }
    }

    // Velocity Array for point data
    vtkSmartPointer<vtkDoubleArray> VelocityPoints = vtkSmartPointer<vtkDoubleArray>::New();
    VelocityPoints->SetName("velocity");
    VelocityPoints->SetNumberOfComponents(3);

    // Print Velocity from bottom to top
    for (int j = 0; j < _grid.domain().size_y + 1; j++) {
        for (int i = 0; i < _grid.domain().size_x + 1; i++) {
            vel[0] = (_field.u(i, j) + _field.u(i, j + 1)) * 0.5;
            vel[1] = (_field.v(i, j) + _field.v(i + 1, j)) * 0.5;
            VelocityPoints->InsertNextTuple(vel);
        }
    }

    // include geometry in output
    for (auto currentCell : _grid.fixed_wall_cells()) {
        int i = currentCell->i();
        int j = currentCell->j();

        if ((i != 0) && (i != _grid.domain().size_x + 1) && (j != 0) && (j != _grid.domain().size_y + 1)) {
            int id = (i - 1) +
                     (j - 1) * _grid.domain().size_x; // CELL: id starts from 0 at the bottom left of the domain (1,1)
            structuredGrid->BlankCell(id);
        }
    }

    // Add Pressure to Structured Grid
    structuredGrid->GetCellData()->AddArray(Pressure);

    // Add Velocity to Structured Grid
    structuredGrid->GetCellData()->AddArray(Velocity);
    structuredGrid->GetPointData()->AddArray(VelocityPoints);

    // Add Temperature to Structured Grid
    structuredGrid->GetCellData()->AddArray(Temperature);

    // Write Grid
    vtkSmartPointer<vtkStructuredGridWriter> writer = vtkSmartPointer<vtkStructuredGridWriter>::New();

    // Create Filename
    std::string outputname =
        _dict_name + '/' + _case_name + "_" + std::to_string(my_rank) + "." + std::to_string(timestep) + ".vtk";

    writer->SetFileName(outputname.c_str());
    writer->SetInputData(structuredGrid);
    writer->Write();
}

void Case::build_domain(Domain &domain, int imax_domain, int jmax_domain, int iproc, int jproc) {

    std::vector<int> processGeometries(6, 0);

    int rank, process;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    if (rank == 0) {                         // master rank
        int imax_proc = imax_domain / iproc; // cells per process x
        int jmax_proc = jmax_domain / jproc; // cells per process y

        // assign first process geometry to master
        domain.iminb = 0;
        domain.jminb = 0;
        domain.imaxb = imax_proc + 2; // include ghost cells (2)
        domain.jmaxb = jmax_proc + 2; // include ghost cells (2)
        domain.size_x = imax_proc;
        domain.size_y = jmax_proc;

        for (int j = 0; j < jproc; ++j) {
            for (int i = 0; i < iproc; ++i) {

                int process_iminb, process_jminb, process_imaxb, process_jmaxb, process_size_x, process_size_y,
                    extra_cells_x, extra_cells_y;

                // specific domain geometry for each process (indexes)
                process_iminb = i * imax_proc;
                process_jminb = j * jmax_proc;
                process_imaxb = (i + 1) * imax_proc + 2; // include ghost cells (2)
                process_jmaxb = (j + 1) * jmax_proc + 2; // include ghost cells (2)
                process_size_x = imax_proc;
                process_size_y = jmax_proc;

                // leftover cells assigned to last process
                if (imax_domain % iproc != 0 && i == iproc - 1) {
                    extra_cells_x = imax_domain % iproc;
                    process_imaxb = process_imaxb + extra_cells_x;
                    process_size_x = process_size_x + extra_cells_x;
                }
                if (jmax_domain % jproc != 0 && j == jproc - 1) {
                    extra_cells_y = jmax_domain % jproc;
                    process_jmaxb = process_jmaxb + extra_cells_y;
                    process_size_y = process_size_y + extra_cells_y;
                }

                process = i + j * iproc;
                processGeometries = {process_iminb, process_jminb,  process_imaxb,
                                     process_jmaxb, process_size_x, process_size_y};

                // send process geometries to processes other than master
                if (process != 0) MPI_Send(processGeometries.data(), 6, MPI_INT, process, 0, MPI_COMM_WORLD);
            }
        }
    }

    else {
        MPI_Recv(processGeometries.data(), 6, MPI_INT, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

        // assign variable values from received data for each process
        domain.iminb = processGeometries[0];
        domain.jminb = processGeometries[1];
        domain.imaxb = processGeometries[2];
        domain.jmaxb = processGeometries[3];
        domain.size_x = processGeometries[4];
        domain.size_y = processGeometries[5];
    }
}
