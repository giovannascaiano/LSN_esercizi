#ifndef POPULATION_H
#define POPULATION_H

#include "random.h"
#include "cromosoma.h"
#include <armadillo>

using namespace std;
using namespace arma;

class population {

    private:
        int _n_cromo;
        field <cromosoma> _cromosoma;
        Random _rnd;

    public: 
        void initialize_pop(int ncities, int ncromo);
        void initialize_pop_parallel(int rank, int ncities, int ncromo); //inizializzo la popolazione di ogni rank in maniera indipendente
        void getPop() const;
        const cromosoma& getCromosoma(int i) const;
        void printPath(mat& points, const string& filepath);
        double Ave_BestHalf(mat distanze);
        void sort(const mat& distanze);
        int selection();
        field <cromosoma> crossover(const cromosoma& genitore1, const cromosoma& genitore2);
        void evolution();
        void mutation();
        void migration(int rank, int size);

};

#endif // POPULATION.H