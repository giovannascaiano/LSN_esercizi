#include "cromosoma.h"
#include "random.h"
#include <cmath>

uvec& cromosoma :: getCromo() {
    return cromo;
}

const uvec& cromosoma::getCromo() const {
    return cromo;
}

void cromosoma :: setCromo(uvec& new_cromo){
    cromo = new_cromo;
}

int cromosoma :: getNcities() const {
    return _n_cities;
}

int cromosoma :: PBC(int i){
    return ((i-1+(_n_cities-1)) % (_n_cities-1)) + 1;     //sta in [1, _n_cities-1]
}

void cromosoma :: initialize_cromo(int ncities){
    _n_cities = ncities;
    cromo.set_size(_n_cities);
    for (int i = 0; i < _n_cities; i++){
            cromo[i] = i;
    }
}

bool cromosoma :: check(){
    if (cromo[0] != 0){
        return false;
    }
    for (int i = 1; i<_n_cities; i++) {
        for (int j = i + 1; j < _n_cities; j++) {
            if (cromo[i]==cromo[j]){
                return false;
            }
        }
    } 
return true;
}

double cromosoma :: getloss(mat distanze) const {
    double sum = 0;

    for (int i = 0; i < _n_cities - 1; i++){
    int d1 = cromo[i];
    int d2 = cromo [i+1];
    sum += distanze(d1,d2);
    }

    sum += distanze(cromo[_n_cities - 1], cromo[0]);

    return sum;
}

void cromosoma :: printloss (mat distanze) const{

    ofstream outFile("Best_Loss.txt");
    if (!outFile) {
      cerr << "Errore nell'apertura del file!" << endl;
      return;
    }

    double sum = 0;

    for (int i = 0; i < _n_cities - 1; i++){
    int d1 = cromo[i];
    int d2 = cromo [i+1];
    sum += distanze(d1,d2);
    outFile << sum << endl;
    }

    sum += distanze(cromo[_n_cities - 1], cromo[0]);
    outFile << sum << endl;

}

/* void cromosoma :: printloss (mat distanze) const {
    ofstream outFile("Best_Loss.txt");

    if (!outFile) {
      cerr << "Errore nell'apertura del file!" << endl;
      return;
    }

    int cities = getNcities();

    for (int i = 0; i < cities - 1; i++) {
        outFile << "Distanza città " << cromo(i) << " e " << cromo (i+1) << "\t" << distanze(i, i+1) << endl;
    }
        outFile << "Distanza città " << cromo(_n_cities-1) << " e " << cromo(0) << "\t" << distanze (_n_cities-1, 0) << endl;

outFile.close();
} */

//funzione che scambia due città
void cromosoma :: swap(int city1, int city2){
    int tmp = cromo [city1];
    cromo [city1] = cromo [city2];
    cromo[city2] = tmp; 
}

//funzione che genera una permutazione randomica
void cromosoma :: randomSwap (Random&rnd){                
    cromo [0] = 0;
    int city1 = static_cast<int>(rnd.Rannyu()*(_n_cities-1)) + 1;    // ho generato un numero tra 1 e 33
    int city2 = static_cast<int>(rnd.Rannyu()*(_n_cities-1)) + 1;   // ne genero un altro

    swap(city1, city2);

    check();
    if (!check()){
    cout << "Vincoli non rispettati dopo lo swap!" << endl;
    }

}

//funzione che genera 32 permutazioni randomiche nel cromosoma (geni tra 1 e 33)
void cromosoma :: permutazione(Random &rnd){     
    cromo[0] = 0;
    for (int i = 1; i < _n_cities; i++){

        int num = static_cast<int>(rnd.Rannyu()*(_n_cities-1)) + 1;    // ho generato un numero tra 1 e 33
        int num2 = static_cast<int>(rnd.Rannyu()*(_n_cities-1)) + 1;   // ne genero un altro
        
        swap(num, num2);
    }

    check();
    if (!check()){
        cout << "Vincoli non rispettati dopo la permutazione!" << endl;
    }

}

//funzione per shiftare un blocco di città
void cromosoma :: shift(Random &rnd){ 

    int n = static_cast<int>(rnd.Rannyu()*(_n_cities-2)) + 1;    //di quanto le shifto (numero tra 1 e 32)
    int m = static_cast<int>(rnd.Rannyu()*(_n_cities-2)) + 1;    //quante città shifto (numero tra 1 e 32)
    int start = static_cast<int>(rnd.Rannyu()*(_n_cities-1)) +1; //da che casella parto (numero tra 1 e 33)

    if (m + n >= _n_cities-1) { //ridimensiono m per non avere problemi di PBC
        m = _n_cities - 1 - n;
    }

//cout << "n =" << n << endl;
//cout << "m =" << m << endl;
//cout << "start =" << start << endl;

    uvec cromo2 = cromo;
    //prendo m città consecutive da start e le sposto di n posizioni
    for (int i = 0; i < m; i++) {
        int from = PBC(start + i);
        int to = PBC(from + n);
        cromo[to] = cromo2[from];
    }
    
    //riempio le caselle vuote con le città che ho rimpiazzato shiftando
    for (int i = 0; i < n; i++) {
        int from = PBC(start + m + i);
        int to = PBC(start + i);
        cromo[to] = cromo2[from];
    }

    check();
    if (!check()){
        cout << "Vincoli non rispettati dopo lo shift!" << endl;
    }
}

//funzione che fa uno swap di due blocchi di città
void cromosoma :: blockSwap (Random &rnd) {

    int m = static_cast<int>(rnd.Rannyu()*((_n_cities/2)-1)) + 1; // m<N/2
    int start = static_cast<int>(rnd.Rannyu()*(_n_cities-1)) +1; 

// cout << "m = " << m << endl;
// cout << "start =" << start << endl; 

    for (int i = start; i < start + m; i++){
        int a = PBC(i+m);
        swap (PBC(i),a);
    }

    check();
    if (!check()){
        cout << "Vincoli non rispettati dopo il block swap!" << endl;
    }
}

//funzione che inverte l'ordine di un blocco di città
void cromosoma :: inversion (Random&rnd) {

    int m = static_cast<int>(rnd.Rannyu()*(_n_cities-1)) + 1;
    int start = static_cast<int>(rnd.Rannyu()*(_n_cities-1-m)) + 1;

// cout << "m = " << m << endl;
// cout << "start = " << start << endl;

    for (int i = 0; i < (m/2); i++){
        swap (start+i,start+m-(i+1));
    }

    check();
    if (!check()){
        cout << "Vincoli non rispettati dopo l'inversione!" << endl;
    }
}

