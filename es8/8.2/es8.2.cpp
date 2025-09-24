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

//errore non a vettori
double devstd (double a2, double a, int i){
	if (i==0) {
		return 0;
    } else {
	    return sqrt((a2 - a*a)/(i)); //i perchè i vettori partono da 0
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

//funzione che calcola la media e l'errore dell'energia (tramite data blocking) - aggiorna con la media un parametro meanE passato dall'esterno
void eval_energy(metropolis& metro, double mu, double sigma, int M, int nblocks, double& meanE, double& errE, double& acc_frac_for_eval) {
    int L = M / nblocks;
    vector<double> blockAv(nblocks, 0.0);

    double x = 0.0;
    double acc = 0.0;

    //equilibrazione
    int equil_steps = 1000;
    for (int i=0; i<equil_steps; i++)
        metro.step_metropolis1D(x, psi2, mu, sigma, acc);

    //campionamento
    for (int b=0; b<nblocks; b++) {
        double sum = 0.0;
        for (int j=0; j<L; j++) {
            metro.step_metropolis1D(x, psi2, mu, sigma, acc);
            sum += eloc(x, mu, sigma);
        }
        blockAv[b] = sum / L;
    }

    //medie cumulative ed errore
    double cum = 0.0, cum2 = 0.0;
    for (int b=0; b<nblocks; ++b) {
        cum  += blockAv[b];
        cum2 += blockAv[b]*blockAv[b];
    }
    double mean = cum / nblocks;
    double mean2 = cum2 / nblocks;
    double err = devstd(mean2, mean, nblocks-1);

    meanE = mean;
    errE  = err;
    acc_frac_for_eval = acc / (equil_steps + M);
}


int main() {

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

double delta = 2.3;
metropolis m(delta);

double T0 = 1.0;              //temperatura iniziale
double T = T0;
double alpha = 0.95;          //fattore per raffreddamento geometrico
int steps_per_T = 10;         //step di SA per ogni valore di temperatura proposto
int max_T_steps = 200;        //# di valori di temperatura proposti
double d_mu = 0.1;            //farò variare mu tra +-dmu
double d_sigma = 0.1;         //idem per sigma

int M_energy = 20000;          //#lanci per valutare l'energia media di uno stato con MC (da usare in eval_energy())
int block_energy = 50;         //#blocchi come sopra

//valori iniziali dei parametri variazionali 
double mu = 0.0;
double sigma = 1.0;

//energia corrente e minima (current, best)
double E_current, Err_current, acc_frac;
eval_energy(m, mu, sigma, M_energy, block_energy, E_current, Err_current, acc_frac);

double bestE = E_current;
double bestErr = Err_current;
double best_mu = mu;
double best_sigma = sigma;

ofstream outSA("OUTPUT/SA_trajectory.dat");
outSA << "#step\tT\tmu\tsigma\tE\tErrE\tacc" << endl;

//simulated annealing
for (int tstep=0; tstep<max_T_steps; tstep++) {
    for (int istep=0; istep<steps_per_T; istep++) {
        //proposta di nuovi parametri
        double mu_new    = mu    + rnd.Rannyu(-d_mu, d_mu);
        double sigma_new = sigma + rnd.Rannyu(-d_sigma, d_sigma);

        //sigma deve rimanere positivo
        if (sigma_new <= 0) continue;

        //calcola energia per i parametri nuovi
        double E_new, Err_new, acc_tmp;
        eval_energy(m, mu_new, sigma_new, M_energy, block_energy, E_new, Err_new, acc_tmp);

        //criterio di accettazione
        double dE = E_new - E_current;
        double r = rnd.Rannyu();
        if (dE < 0 || r < exp(-dE / T)) {
            mu = mu_new;
            sigma = sigma_new;
            E_current = E_new;
            Err_current = Err_new;
            }

        // aggiorno minimo globale (solo per riferimento, non per stampa)
        if (E_current < bestE) {
            bestE = E_current;
            bestErr = Err_current;
            best_mu = mu;
            best_sigma = sigma;
        }

        // stampo l'energia corrente passo passo
        outSA << tstep << "\t" << T << "\t" << mu << "\t" << sigma << "\t" << E_current << "\t" << Err_current << "\t" << acc_tmp << endl;
    }
    //dopo 10 step, raffreddo
    T *= alpha;
}

outSA.close();

return 0;
}