#include "point.h"
#include "random.h"
#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>

using namespace std;

double error (const vector<double>& AV, const vector<double>& AV2, int nblocco, int step) {
    if (nblocco==0){
        return 0;
    } else {
        double var = (AV2[step] - (AV[step] * AV[step]));
        return sqrt(var/nblocco);
   }
}

int main (){

//inizializzo il random generator
Random rnd;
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
            rnd.SetRandom(seed,p1,p2);
        }
    }
      input.close();
} else cerr << "PROBLEM: Unable to open seed.in" << endl;

int M = 10000;      //simulazioni di rw
int nstep = 100;    //step per ogni simulazione
int N = 100;        //blocchi
int L = M/N;        //walker per blocco

//vettori per la media a blocchi
vector<double> block_av(nstep, 0.0);
vector<double> block_av2(nstep, 0.0);
vector<double> cu_av(nstep, 0.0);
vector<double> cu_av2(nstep, 0.0);
vector<double> unc(nstep, 0.0);
 
point o (0,0,0);                             //origine rispetto alla quale calcolare la distanza

//ESERCIZIO 2.2.1: RANDOM WALK DISCRETO

for (int i=0; i<N; i++){                     //ciclo sui blocchi
    vector <double> r2(nstep,0); 
                 
    for(int j=0; j<L; j++){                  //ciclo sugli elementi del blocco
        point p(0,0,0);
        for (int h=0; h<nstep; h++){               
            int d = (int)(rnd.Rannyu(0, 6));
            switch (d){
                case 0: p.SetX(p.GetX()+1); break;
                case 1: p.SetX(p.GetX()-1); break;
                case 2: p.SetY(p.GetY()+1); break;
                case 3: p.SetY(p.GetY()-1); break;
                case 4: p.SetZ(p.GetZ()+1); break;
                case 5: p.SetZ(p.GetZ()-1); break;
                default: cout << "direzione del RW non identificata" << endl;
            }
            r2[h] += pow(p.distanza(o),2);        
        } 
    }
//media dei walker nel blocco (in funzione dello step)
    for (int step = 0; step<nstep; step++){
        r2[step] /= L;
        double r_sqrt = sqrt(r2[step]);
        block_av[step] = r_sqrt;
        block_av2[step] = r_sqrt * r_sqrt;
    }
//aggiorno la media progressiva fino al blocco i
    for (int step = 0; step<nstep; step++){
        cu_av[step] = (cu_av[step]*i + block_av[step])/(i+1);
        cu_av2[step] = (cu_av2[step]*i + block_av2[step])/(i+1);
    }
}
//calcolo l'errore
for (int step = 0; step < nstep; step++){
    unc[step] = error(cu_av, cu_av2, N, step);
}

//Scrittura dei dati nel file
ofstream out1("OUTPUT/discrete_RW.txt");   
if (!out1) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
}  
for (int i = 0; i < nstep; i++) {
    out1 << cu_av[i] << "\t" << unc[i] << endl;
}
out1.close();

//ESERCIZIO 2.2.2: RANDOM WALK CONTINUO

//azzero i vettori per la media a blocchi
block_av.assign(nstep, 0.0);
block_av2.assign(nstep, 0.0);
cu_av.assign(nstep, 0.0);
cu_av2.assign(nstep, 0.0);
unc.assign(nstep, 0.0);

for (int i=0; i<N; i++){                     //ciclo sui blocchi
    vector <double> r2(nstep,0); 
                 
    for(int j=0; j<L; j++){                  //ciclo sugli elementi del blocco
        point p(0,0,0);
        for (int h=0; h<nstep; h++){  
//genero gli angoli (theta con inverso cumulativa) 
            double phi = rnd.Rannyu(0,2*M_PI);
            double theta = acos(1.0 - 2.0*rnd.Rannyu());
//aggiorno le coordinate del walker
            p.SetX(p.GetX() + sin(theta)*cos(phi));
	        p.SetY(p.GetY() + sin(theta)*sin(phi));
	        p.SetZ(p.GetZ() + cos(theta));
            r2[h] += pow(p.distanza(o),2);        
        } 
    }
//media dei walker nel blocco (in funzione dello step)
    for (int step = 0; step<nstep; step++){
        r2[step] /= L;
        double r_sqrt = sqrt(r2[step]);
        block_av[step] = r_sqrt;
        block_av2[step] = r_sqrt * r_sqrt;
    }
//aggiorno la media progressiva fino al blocco i
    for (int step = 0; step<nstep; step++){
        cu_av[step] = (cu_av[step]*i + block_av[step])/(i+1);
        cu_av2[step] = (cu_av2[step]*i + block_av2[step])/(i+1);
    }
}
//calcolo l'errore
for (int step = 0; step < nstep; step++){
    unc[step] = error(cu_av, cu_av2, N, step);
}

//Scrittura dei dati nel file
ofstream out2("OUTPUT/continuum_RW.txt");   
if (!out2) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
}  
for (int i = 0; i < nstep; i++) {
    out2 << cu_av[i] << "\t" << unc[i] << endl;
}
out2.close();

return 0;
}