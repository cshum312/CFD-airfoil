#pragma once

#include "Datastructures.hpp"

/**
 * @brief Class for communication.
 *
 */

class Communication {
  public:
    /**
     * @brief Method to initialize communication
     *
     * @param[in] Number of arguments in command line
     * @param[in] Arguments in command line
     */
    static void init_parallel(int argc, char **argv);

    /**
     * @brief Method to finalize communication
     */
    static void finalize();

    /**
     * @brief Method to communicate a field
     *
     * @param[in] Field variable to be communicated
     */
    static void communicate(Matrix<double> &);

    /**
     * @brief Method to find minimum across all processes
     *
     * @param[in] rank of the process
     * @param[out] minimum across all processes
     */
    static double reduce_min(double);

    /**
     * @brief Method to find sum across all processes
     *
     * @param[in] rank of the process
     * @param[out] sum across all processes
     */
    static double reduce_sum(double);

    inline static int iproc, jproc;

  private:
};