SYSTEM     = x86-64_linux
LIBFORMAT  = static_pic

CPLEXDIR      =/opt/ibm/ILOG/CPLEX_Studio_Community2212/cplex
#CPLEXDIR      = /softs/ibm/ILOG/CPLEX_Studio1262/cplex

#CC  = g++ -O3
CC  = g++ -g

COPT  = -m64 -fPIC -fno-strict-aliasing

CPLEXLIBDIR   = $(CPLEXDIR)/lib/$(SYSTEM)/$(LIBFORMAT)
CLNDIRS   = -L$(CPLEXLIBDIR)
CLNFLAGS  = -lcplex -lm -lpthread -ldl
CPLEXINCDIR   = $(CPLEXDIR)/include
CFLAGS  = $(COPT)  -I$(CPLEXINCDIR)

opt: main.o pricing.o master.o solver.o globalvariables.o qinstance.o
	$(CC) $(CFLAGS) $(CLNDIRS)  -o cpsolver main.o pricing.o master.o solver.o globalvariables.o qinstance.o $(CLNFLAGS)

qinstance.o: src/qinstance.h src/qinstance.cpp src/solver.cpp
	$(CC) -c $(CFLAGS) src/qinstance.cpp -o qinstance.o

main.o: src/main.cpp src/parameters.h 
	$(CC) -c $(CFLAGS) src/main.cpp -o main.o

solver.o: src/solver.cpp src/solvers.h 
	$(CC) -c $(CFLAGS) src/solver.cpp -o solver.o

pricing.o: src/pricing.h src/pricing.cpp src/parameters.h
	$(CC) -c $(CFLAGS) src/pricing.cpp -o pricing.o

master.o: src/master.h src/master.cpp src/parameters.h 
	$(CC) -c $(CFLAGS) src/master.cpp -o master.o

globalvariables.o: src/globalvariables.cpp src/globalvariables.h 
	$(CC) -c $(CFLAGS) src/globalvariables.cpp -o globalvariables.o


clean:
	rm -rf *.o *~ cpsolver 

.PHONY: clean

# Local Variables:
# mode: makefile
# End:
