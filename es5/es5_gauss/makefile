CC = g++
CFLAGS = -Wall -O3 --std=c++11

es5_gauss : es5_gauss.o random.o metropolis.o
	$(CC) es5_gauss.o random.o metropolis.o -o es5_gauss

es5_gauss.o : es5_gauss.cpp metropolis.h point.h random.h
	$(CC) -c es5_gauss.cpp -o es5_gauss.o $(CFLAGS)

random.o : random.cpp random.h
	$(CC) -c random.cpp -o random.o $(CFLAGS)

metropolis.o : metropolis.cpp metropolis.h point.h random.h
	$(CC) -c metropolis.cpp -o metropolis.o $(CFLAGS)

clean :
	rm -f *.o es5_gauss seed.out
