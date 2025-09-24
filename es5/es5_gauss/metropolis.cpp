#include "metropolis.h"
#include "point.h"
#include <iostream>
#include <fstream>

using namespace std;

//costruttore che inizializza il random generator e definisce un valore di delta
metropolis::metropolis(double delta) {
    int seed[4];
    int p1, p2;
    ifstream Primes("Primes");
    if (Primes.is_open()){
        Primes >> p1 >> p2 ;
    } else cerr << "PROBLEM: Unable to open Primes" << endl;
    Primes.close();
 
    ifstream input("seed.in");
    string property;
    if (input.is_open()){
        while ( !input.eof() ){
            input >> property;
            if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                _rnd.SetRandom(seed,p1,p2);
            }
        }
        input.close();
    } else cerr << "PROBLEM: Unable to open seed.in" << endl;

    _delta = delta;
}


void metropolis :: step_metropolis_unif(point& p, double (*psi)(point&, double), double& acc){

    //propongo un punto p_new
    point p_new;
    p_new.SetX(p.GetX()+_rnd.Rannyu(-_delta, _delta));
    p_new.SetY(p.GetY()+_rnd.Rannyu(-_delta, _delta));
    p_new.SetZ(p.GetZ()+_rnd.Rannyu(-_delta, _delta));

    //calcolo le probabilità
    double prob_old = psi(p, 1);
    double prob_new = psi(p_new, 1);

    double A = min(1.0, prob_new/prob_old); //accettazione

    double r = _rnd.Rannyu();

    if (r < A) {
        p.SetX(p_new.GetX());
        p.SetY(p_new.GetY());
        p.SetZ(p_new.GetZ());
        acc ++;
    } 
}

void metropolis :: step_metropolis_gauss(point& p, double (*psi)(point&, double), double& acc){

    //propongo un punto p_new
    point p_new;
    p_new.SetX(p.GetX()+_rnd.Gauss(0, _delta));
    p_new.SetY(p.GetY()+_rnd.Gauss(0, _delta));
    p_new.SetZ(p.GetZ()+_rnd.Gauss(0, _delta));

    //calcolo le probabilità
    double prob_old = psi(p, 1);
    double prob_new = psi(p_new, 1);

    double A = min(1.0, prob_new/prob_old); //accettazione

    double r = _rnd.Rannyu();

    if (r < A) {
        p.SetX(p_new.GetX());
        p.SetY(p_new.GetY());
        p.SetZ(p_new.GetZ());
        acc ++;
    } 
}

