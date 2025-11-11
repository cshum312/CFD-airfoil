#include "Communication.hpp"
#include <mpi.h>

void Communication::init_parallel(int argc, char **argv) { MPI_Init(&argc, &argv); }

void Communication::finalize() { MPI_Finalize(); }

void Communication::communicate(Matrix<double> &field) {

    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    int i = rank % iproc;
    int j = (rank - i) / iproc;

    int data_cols = field.num_cols();
    int data_rows = field.num_rows();

    std::vector<double> send_buffer, recv_buffer;

    int left_rank, right_rank, top_rank, bottom_rank;

    // get left rank
    if (i - 1 >= 0) {
        left_rank = (i - 1) + j * iproc;
    } else {
        left_rank = MPI_PROC_NULL;
    }

    // get right rank
    if (i + 1 < iproc) {
        right_rank = (i + 1) + j * iproc;
    } else {
        right_rank = MPI_PROC_NULL;
    }

    // get top rank
    if (j + 1 < jproc) {
        top_rank = i + (j + 1) * iproc;
    } else {
        top_rank = MPI_PROC_NULL;
    }

    // get bottom rank
    if (j - 1 >= 0) {
        bottom_rank = i + (j - 1) * iproc;
    } else {
        bottom_rank = MPI_PROC_NULL;
    }

    // communicate left
    if (left_rank != MPI_PROC_NULL) {
        send_buffer.resize(data_rows);
        recv_buffer.resize(data_rows);

        for (auto k = 0; k < data_rows; ++k) {
            send_buffer[k] = field(1, k);
        }

        MPI_Sendrecv(send_buffer.data(), data_rows, MPI_DOUBLE, left_rank, 0, recv_buffer.data(), data_rows, MPI_DOUBLE,
                     left_rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

        for (auto k = 0; k < data_rows; ++k) {
            field(0, k) = recv_buffer[k];
        }
    }

    // communicate right
    if (right_rank != MPI_PROC_NULL) {
        send_buffer.resize(data_rows);
        recv_buffer.resize(data_rows);

        for (auto k = 0; k < data_rows; ++k) {
            send_buffer[k] = field(data_cols - 2, k);
        }

        MPI_Sendrecv(send_buffer.data(), data_rows, MPI_DOUBLE, right_rank, 0, recv_buffer.data(), data_rows,
                     MPI_DOUBLE, right_rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

        for (auto k = 0; k < data_rows; ++k) {
            field(data_cols - 1, k) = recv_buffer[k];
        }
    }

    // communicate top
    if (top_rank != MPI_PROC_NULL) {
        send_buffer.resize(data_cols);
        recv_buffer.resize(data_cols);

        for (auto k = 0; k < data_cols; ++k) {
            send_buffer[k] = field(k, data_rows - 2);
        }

        MPI_Sendrecv(send_buffer.data(), data_cols, MPI_DOUBLE, top_rank, 0, recv_buffer.data(), data_cols, MPI_DOUBLE,
                     top_rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

        for (auto k = 0; k < data_cols; ++k) {
            field(k, data_rows - 1) = recv_buffer[k];
        }
    }

    // communicate bottom
    if (bottom_rank != MPI_PROC_NULL) {
        send_buffer.resize(data_cols);
        recv_buffer.resize(data_cols);

        for (auto k = 0; k < data_cols; ++k) {
            send_buffer[k] = field(k, 1);
        }

        MPI_Sendrecv(send_buffer.data(), data_cols, MPI_DOUBLE, bottom_rank, 0, recv_buffer.data(), data_cols,
                     MPI_DOUBLE, bottom_rank, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

        for (auto k = 0; k < data_cols; ++k) {
            field(k, 0) = recv_buffer[k];
        }
    }
}

double Communication::reduce_min(double rank) {
    double min_value{0};
    MPI_Allreduce(&rank, &min_value, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    return min_value;
}

double Communication::reduce_sum(double rank) {
    double sum{0};
    MPI_Allreduce(&rank, &sum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return sum;
}
