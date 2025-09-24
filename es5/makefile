CC = g++
CFLAGS = -Wall -O3 --std=c++11

es5 : es5.o random.o metropolis.o
	$(CC) es5.o random.o metropolis.o -o es5

es5.o : es5.cpp metropolis.h point.h random.h
	$(CC) -c es5.cpp -o es5.o $(CFLAGS)

random.o : random.cpp random.h
	$(CC) -c random.cpp -o random.o $(CFLAGS)

metropolis.o : metropolis.cpp metropolis.h point.h random.h
	$(CC) -c metropolis.cpp -o metropolis.o $(CFLAGS)

clean :
	rm -f *.o es5 seed.out
