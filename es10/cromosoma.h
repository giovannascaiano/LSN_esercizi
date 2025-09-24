#ifndef CROMOSOMA_H
#define CROMOSOMA_H

#include "random.h"
#include <iostream>
#include <armadillo>

using namespace std;
using namespace arma;


class cromosoma {

    private: 
        int _n_cities;
        uvec cromo;

    public:
        uvec& getCromo();               //per scrivere e leggere 
        const uvec& getCromo() const;   //solo lettura, può essere chiamata su oggetti const
        int getNcities() const;
        void setCromo(uvec& new_cromo);
        int PBC(int i);  
        void initialize_cromo(int ncities);
        bool check();
        double getloss(mat distanze) const;
        void printloss (mat distanze) const;
        void swap(int city1, int city2);
        void randomSwap(Random &rnd);
        void permutazione(Random &rnd);
        void shift(Random &rnd);
        void blockSwap(Random &rnd);
        void inversion(Random&rnd);

};

#endif // CROMOSOMA_H
