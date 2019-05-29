#ifndef RESBOS_MPI_HH
#define RESBOS_MPI_HH

namespace ResBos {

class MPI {
    public: 
        MPI() {
#ifdef USING_MPI
            MPI_Comm_size(MPI_COMM_WORLD, &size);
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
        }

    private:
        int rank, size;
};

}

#endif
