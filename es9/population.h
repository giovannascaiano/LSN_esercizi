#ifndef POPULATION_H
#define POPULATION_H

#include "random.h"
#include "cromosoma.h"
#include <armadillo>

using namespace std;
using namespace arma;

class population {

    private:
        const int _n_cromo =  200;
        field <cromosoma> _cromosoma;
        Random _rnd;

    public: 
        void initialize_pop();
        void getPop() const;
        const cromosoma& getCromosoma(int i) const;
        void printPath(mat& points);
        double Ave_BestHalf(mat distanze);
        void sort(const mat& distanze);
        int selection();
        field <cromosoma> crossover(const cromosoma& genitore1, const cromosoma& genitore2);
        void evolution();
        void mutation();

};

#endif // POPULATION_H