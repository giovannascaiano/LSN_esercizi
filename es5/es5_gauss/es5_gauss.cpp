#include "random.h"
#include "point.h"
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
//funzione probabilità stato 1s
double psi_100(point& p, double a0) {
    double r = p.mod();

    double psi = (pow(a0, -3.0/2.0)/sqrt(M_PI))*exp(-r/a0);
    return psi*psi;
}
//funzione probabilità stato 2p
double psi_210(point& p, double a0) {
    double r = p.mod();
    if (r == 0) return 0.0;     //per evitare divisioni per zero
    double costheta = p.GetZ()/r;

    double psi = (pow(a0, -5.0/2.0)/8.0)*sqrt(2/M_PI)*r*exp(-r/(2*a0))*costheta;
    return psi*psi;
}

int main() {

int M = 100000;      //lanci
int N = 100;         //blocchi
int step = M/N;      //step in ogni blocco

//PARTE 1: CAMPIONAMENTO GROUND STATE 1S ////////////////////////////////////////

//vettori per media a blocchi:
vector<double> block_av(N, 0.0);
vector<double> block_av2(N, 0.0);
vector<double> cu_av(N, 0.0);
vector<double> cu_av2(N, 0.0);
vector<double> unc(N, 0.0);

double sigma1s = 0.9;
metropolis m(sigma1s);          //costruisco un oggetto metropolis e setto il delta
point p (0,0,0);              //punto di partenza 
double acc = 0;               //accumulatore del numero di punti accettati
//vector<double> r_values;    //vettore per accumulare i valori di r nella fase di equilibrazione

//fase di equilibrazione e verifica accettazione
ofstream equil1s ("OUTPUT/equilibrazione1s.dat");
double sum = 0.0;
int count = 0;
for (int i=0; i<1000; i++) {
    m.step_metropolis_gauss(p, psi_100, acc);
    double r = p.mod();
    sum += r;
    count++;
    double mean_r = sum/count;
    //cout << "Step " << i << ", media r = " << sum / count << endl;
    equil1s <<  i << "\t" << mean_r << endl;
}
equil1s.close();

double accettazione = acc /1000.0;  
cout << "Accettazione 1s: " << accettazione*100 << " %" << endl;

//creo i file di output
ofstream positions1s("OUTPUT/positions1s.dat");
ofstream average1s("OUTPUT/average1s.dat");
if (!positions1s || !average1s) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
}

//simulazione e media a blocchi
for (int i=0; i<N; i++){                            //ciclo sui blocchi
    double sum = 0;
    
    for(int j=0; j<step; j++){                      //ciclo sugli elementi del blocco
        m.step_metropolis_gauss(p, psi_100, acc);
        double r = p.mod();
        sum += r;
        positions1s << p.GetX() << "\t" << p.GetY() << "\t" << p.GetZ() << endl;
    }
    
    block_av[i] = sum/step;                      
    block_av2[i] = block_av[i] * block_av[i]; 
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
// Scrittura delle medie nel file
for (int i = 0; i < N; i++) {
    average1s << cu_av[i] << "\t" << unc[i] << endl;
}
positions1s.close();
average1s.close();

//PARTE 2: CAMPIONAMENTO STATO ECCITATO 2P ////////////////////////////////////////
//azzero gli oggetti per riutilizzarli 
for (int i = 0; i < N; i++){
    block_av[i] = 0;
    block_av2[i] = 0;
    cu_av[i] = 0;
    cu_av2[i] = 0;
    unc[i] = 0;
}
acc = 0;
accettazione = 0;
sum = 0;
count = 0;

double sigma2p = 2.0;
metropolis n(sigma2p);
point q(0,0,5);

//fase di equilibrazione e verifica accettazione
ofstream equil2p ("OUTPUT/equilibrazione2p.dat");
for (int i=0; i<2000; i++) {
    n.step_metropolis_gauss(q, psi_210, acc);
    double r = q.mod();
    sum += r;
    count++;
    double mean_r = sum/count;
    //cout << "Step " << i << ", media r = " << sum / count << endl;
    equil2p <<  i << "\t" << mean_r << endl;
}
equil2p.close();

accettazione = acc / 2000.0;  
cout << "Accettazione 2p: " << accettazione*100 << " %" << endl;

//creo i file di output
ofstream positions2p("OUTPUT/positions2p.dat");
ofstream average2p("OUTPUT/average2p.dat");
if (!positions2p || !average2p) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
}

//simulazione e media a blocchi
for (int i=0; i<N; i++){                            //ciclo sui blocchi
    double sum = 0;
    
    for(int j=0; j<step; j++){                      //ciclo sugli elementi del blocco
        n.step_metropolis_gauss(q, psi_210, acc);
        double r = q.mod();
        sum += r;
        positions2p << q.GetX() << "\t" << q.GetY() << "\t" << q.GetZ() << endl;
    }
    
    block_av[i] = sum/step;                      
    block_av2[i] = block_av[i] * block_av[i]; 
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
// Scrittura dei dati nel file
for (int i = 0; i < N; i++) {
    average2p << cu_av[i] << "\t" << unc[i] << endl;
}
positions2p.close();
average2p.close();

return 0;
}
