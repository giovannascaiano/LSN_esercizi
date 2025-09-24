#ifndef POINTSGENERATOR_H
#define POINTSGENERATOR_H

#include "random.h"
#include <cmath>
#include <iostream>
#include <armadillo>
#include <fstream> 

using namespace std;
using namespace arma;

mat randomCircle(int n, double r);
mat randomSquare(int n, double l);
mat calculateDistance (mat points);
void printPoints(mat points);
void printDistance(mat distance);


#endif // POINTSGENERATOR_H