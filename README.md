# Group C CFD Practical Course

Members: Chih-Ting Chen (@chih\_ting\_chen), Hsuan-Chu Chen (@hcchen), Chantelle Shum (@cshum)

## Introduction 

This repository contains code to run fluid simulation cases. It is built from the provided Fluidchen CFD solver. The skeleton can be found [here](https://gitlab.lrz.de/tum-i05/public/fluidchen-skeleton/-/tree/master/), kindly provided by TUM Informatics. The worksheet reports are found in other .md files in the parent directory.

## Reports

Worksheet 1: [Lid Driven Cavity](/WS1_report.md)

Worksheet 2: [Arbitrary Geometries and Energy Transport](/WS2_report.md)

Worksheet 3: [Parallelization](/WS3_report.md)

## Software Requirements (Quoted from Fluidchen README.md)

This code is known to work on all currently supported Ubuntu LTS versions (22.04, 20.04).
In particular, you will need:

- A recent version of the GCC compiler (>9.1). Other compilers should also work, but you may need to tweak the CMakeLists.txt file (contributions welcome). GCC 9.3, 11.2 and 13.2 are known to work.
- CMake, to configure the build.
- The VTK library, to generate result files. libvtk7 and libvtk9 are known to work.
- OpenMPI (not for the skeleton, but when you implement parallelization).

Get the dependencies on Ubuntu:

```shell
sudo apt-get update
sudo apt-get upgrade
sudo apt-get install build-essential cmake libvtk7-qt-dev openmpi-bin libopenmpi-dev
```

## How to Run

1. **Building the program**:
   - Open terminal in the project directory (/group-c-cfd-lab/)
   - Use the following commands in the project directory:
   
   ```shell
    git clone https://gitlab.lrz.de/cfd-lab/group-c-cfd-lab.git
    mkdir build
    cd build
    cmake ..
    make
   ```

2. **Running the program**:
   - Open terminal in the project directory (/group-c-cfd-lab/)
   - Use the following commands in the project directory, where the case file is included as an input parameter:
   
   ```shell
    cd build
    ./fluidchen ../example_cases/LidDrivenCavity/LidDrivenCavity.dat
   ```
   
The `.vtk` outputs will be created and saved in the output folder `../example_cases/LidDrivenCavity/LidDrivenCavity_Output`.
