#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>

using namespace std;

double error(const vector<double>& AV, const vector<double>& AV2, int n) {
    if (n==0){
        return 0;
    } else {
        return sqrt((AV2[n]- (AV[n] * AV[n]))/n);
    }
}

//funzione che calcola direttamente il prezzo finale
double price(double S_0, double r, double sigma, double t, double gauss) {
    double S = 0;
    S = S_0*exp(((r-(0.5*sigma*sigma))*t)+sigma*sqrt(t)*gauss);
    return S;
}

 //sampling discretizzato
double disc_price(double S_0, double r, double sigma, double dt, double gauss) {
    double S = S_0 * exp( (r - 0.5*sigma*sigma)*dt + sigma*sqrt(dt)*gauss );
    return S;
}

int main (){

//Random generator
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

//parametri
double S_0 = 100;
double K = 100;
double r = 0.1;
double sigma = 0.25;
double T = 1;

int M = 100000; //lanci
int N = 100;    //blocchi
int L = M/N;    //lanci per blocco

//vettori per media a blocchi
vector<double> call_av(N, 0.0);
vector<double> put_av(N, 0.0);
vector<double> call_av2(N, 0.0);
vector<double> put_av2(N, 0.0);
vector<double> call_cu_av(N, 0.0);
vector<double> call_cu_av2(N, 0.0);
vector<double> put_cu_av(N, 0.0);
vector<double> put_cu_av2(N, 0.0);
vector<double> call_unc(N, 0.0);
vector<double> put_unc(N, 0.0);

//ESERCIZIO 3.1 - campionare direttamente il prezzo finale 

for (int i=0; i<N; i++){            //ciclo sui blocchi
    double call_sum = 0;
    double put_sum = 0;
    
    for(int j=0; j<L; j++){         //ciclo sugli elementi del blocco
        double gauss = rnd.Gauss(0,1);
        double S_T = price(S_0, r, sigma, T, gauss);
        call_sum += (exp(-r*T))*max(0.0, S_T-K);
        put_sum += (exp(-r*T)*max(0.0, K-S_T));
    }
    
    call_av[i] = call_sum/L;             
    put_av[i] = put_sum/L;
    call_av2[i] = call_av[i] * call_av[i];  
    put_av2[i] = put_av[i] * put_av[i];
}
    
//media cumulativa
for (int i=0; i<N; i++){
    for (int j=0; j<=i; j++){
        call_cu_av[i] += call_av[j];      
        put_cu_av[i] += put_av[j];
        call_cu_av2[i] += call_av2[j];
        put_cu_av2[i] += put_av2[j];
    }

    call_cu_av[i] /= (i+1);
    put_cu_av[i] /= (i+1);
    call_cu_av2[i] /= (i+1);
    put_cu_av2[i] /= (i+1);

    call_unc[i] = error(call_cu_av, call_cu_av2, i);
    put_unc[i] = error(put_cu_av, put_cu_av2, i);
}
    
//Scrittura dei dati nei file di output
ofstream out_c1("OUTPUT/direct_call.txt"), out_p1("OUTPUT/direct_put.txt");

if (!out_c1||!out_p1) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
}

for (int i = 0; i < N; i++) {
    out_c1 << call_cu_av[i] << "\t" << call_unc[i] << endl;
}
for (int i = 0; i < N; i++) {
    out_p1 << put_cu_av[i] << "\t" << put_unc[i] << endl;
}
out_c1.close();
out_p1.close();

//ESERCIZIO 3.2 - campionare la funzione prezzo in maniera discreta
//riazzero i vettori per riutilizzarli
//vettori per media a blocchi
for (int i=0; i<N; i++){
    call_av[i] = 0;
    put_av[i] = 0;
    call_av2[i] = 0;
    put_av2[i] = 0;
    call_cu_av[i] = 0;
    call_cu_av2[i] = 0;
    put_cu_av[i] = 0;
    put_cu_av2[i] = 0;
    call_unc[i] = 0;
    put_unc[i] = 0;
}

int B = 100;       //numero di intervalli di tempo
double dt = T/B;   //intervallo di tempo

for (int i=0; i<N; i++){            //ciclo sui blocchi
    double call_sum = 0;
    double put_sum = 0;
    
    for(int j=0; j<L; j++){         //ciclo sugli elementi del blocco
        double S = S_0;
        for (int k=0; k<B; k++){
            double z = rnd.Gauss(0,1);
            S = disc_price(S, r, sigma, dt, z);
        }
        call_sum += (exp(-r*T))*max(0.0, S-K);
        put_sum += (exp(-r*T)*max(0.0, K-S));
    }
    
    call_av[i] = call_sum/L;             
    put_av[i] = put_sum/L;
    call_av2[i] = call_av[i] * call_av[i];  
    put_av2[i] = put_av[i] * put_av[i];
}
    
//media cumulativa
for (int i=0; i<N; i++){
    for (int j=0; j<=i; j++){
        call_cu_av[i] += call_av[j];      
        put_cu_av[i] += put_av[j];
        call_cu_av2[i] += call_av2[j];
        put_cu_av2[i] += put_av2[j];
    }

    call_cu_av[i] /= (i+1);
    put_cu_av[i] /= (i+1);
    call_cu_av2[i] /= (i+1);
    put_cu_av2[i] /= (i+1);

    call_unc[i] = error(call_cu_av, call_cu_av2, i);
    put_unc[i] = error(put_cu_av, put_cu_av2, i);
}
    
//Scrittura dei dati nei file di output
ofstream out_c2("OUTPUT/discrete_call.txt"), out_p2("OUTPUT/discrete_put.txt");

if (!out_c2||!out_p2) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
}

for (int i = 0; i < N; i++) {
    out_c2 << call_cu_av[i] << "\t" << call_unc[i] << endl;
}
for (int i = 0; i < N; i++) {
    out_p2 << put_cu_av[i] << "\t" << put_unc[i] << endl;
}
out_c2.close();
out_p2.close();

return 0;
}