#ifndef METROPOLIS_H
#define METROPOLIS_H

#include <iostream>
#include <cmath>
#include "point.h"
#include "random.h"

using namespace std;

class metropolis {

    private:
        double _delta;
        Random _rnd;

    public: 
        metropolis(double delta); //costruttore
        void step_metropolis_unif(point& p, double (*psi)(point&, double), double& acc); //funzione che esegue uno step, con probabilità di transizione uniforme
        void step_metropolis1D(double& x, double (*psi)(double, double, double), double mu, double sigma, double& acc);
};

#endif // METROPOLIS_H

