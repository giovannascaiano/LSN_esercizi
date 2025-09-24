#include "random.h"
#include "metropolis.h"
#include <iostream>
#include <fstream>
#include <vector>
using namespace std;

double error (const vector<double>& AV, const vector<double>& AV2, int n) {
    if (n==0){
        return 0;
    } else {
        return sqrt((AV2[n]- (AV[n] * AV[n]))/n);
    }
}

//trial wave function
double psi(double x, double mu, double sigma){
    double psi = exp((-pow(x-mu,2))/(2*pow(sigma,2)))+exp((-pow(x+mu,2))/(2*pow(sigma,2)));
    return psi;
}

//modulo quadro della trial function
double psi2(double x, double mu, double sigma){
    double psi = exp((-pow(x-mu,2))/(2*pow(sigma,2)))+exp((-pow(x+mu,2))/(2*pow(sigma,2)));
    return psi*psi;
}

//derivata seconda della trial function
double d2psi(double x, double mu, double sigma) {
   double d2psi = (pow(x - mu, 2) - pow(sigma, 2)) * exp(-pow(x - mu, 2) / (2 * pow(sigma, 2))) / pow(sigma, 4)+ (pow(x + mu, 2) - pow(sigma, 2)) * exp(-pow(x + mu, 2) / (2 * pow(sigma, 2))) / pow(sigma, 4);
   return d2psi;
}

//potenziale
double V(double x){
    return pow(x,4) - (5.0/2.0)*pow(x,2);
}

//energia locale
double eloc(double x, double mu, double sigma){
    return (-0.5*d2psi(x,mu,sigma)/psi(x,mu,sigma))+V(x);
}

int main() {

int M = 100000;      //lanci
int N = 100;         //blocchi
int step = M/N;      //step in ogni blocco

//vettori per media a blocchi:
vector<double> block_av(N, 0.0);
vector<double> block_av2(N, 0.0);
vector<double> cu_av(N, 0.0);
vector<double> cu_av2(N, 0.0);
vector<double> unc(N, 0.0);

double sigma = 0.602276;
double mu = 0.79214;
double delta = 2.4;
double x = 0.0;
double acc = 0.0;

metropolis m(delta);

//fase di equilibrazione e verifica accettazione
for (int i=0; i<1000; i++) {
    m.step_metropolis1D(x, psi2, mu, sigma, acc);
}
double accettazione = acc / 1000.0;  
cout << "Accettazione dopo equilibrazione: " << accettazione*100 << " %" << endl; 

//creazione dei file di output
ofstream energy("OUTPUT/energy.dat");
ofstream psi_file("OUTPUT/psi.dat");
ofstream acc_file("OUTPUT/acceptance.dat");
if (!energy || !psi_file || !acc_file) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
}
psi_file << "sigma = " << sigma << "\t" << "mu = " << mu << endl;

//simulazione e media a blocchi
for (int i=0; i<N; i++){                            //ciclo sui blocchi
    double sum = 0;
    double acc_start = acc;                         //accettazione iniziale del blocco 
    
    for(int j=0; j<step; j++){                      //ciclo sugli elementi del blocco
        m.step_metropolis1D(x, psi2, mu, sigma, acc);
        sum += eloc(x,mu,sigma);
        psi_file << x << endl;                           //salvo i valori campionati
    }
    
    block_av[i] = sum/step;                      
    block_av2[i] = block_av[i] * block_av[i]; 

    //accettazione cumulativa fino a questo blocco
    double acc_blocco = (acc - acc_start) / step;
    acc_file << i+1 << "\t" << acc_blocco << endl;
}
    
for (int i=0; i<N; i++){
    for (int j=0; j<=i; j++){
        cu_av[i] += block_av[j];      //somme cumulative
        cu_av2[i] += block_av2[j];    
    }
    cu_av[i] /= (i+1);                //medie cumulative
    cu_av2[i] /= (i+1);              
    unc[i] = error(cu_av, cu_av2, i);
}

// Scrittura nel file
energy << "sigma = " << sigma << "\t" << "mu = " << mu << endl;
for (int i = 0; i < N; i++) {
    energy << i+1 << "\t" << cu_av[i] << "\t" << unc[i] << endl;
}
energy.close();
psi_file.close();
acc_file.close();

return 0;
}