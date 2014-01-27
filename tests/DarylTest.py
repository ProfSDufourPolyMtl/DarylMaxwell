#!/usr/bin/python
# -*- coding: utf-8 -*-
import os
import sys
import time
import rules
from math import sqrt, pow, fabs

# Compilation 
def CompileProblem(problem, equation):
	command = 'cd ' + problem + '; make ' + equation
	os.system(command)

# Résolution
def SolveProblem(problem):
	command = 'cd ' + problem + '; ./bin/Daryl.py ' + problem + '.data ' + problem + '.mesh'
	os.system(command)

# Comparaison
def CompareProblemSolution(problem, res):
	refpath  = './' + problem +'/ref/'
	solpath  = './' + problem +'/sol/'
	
	solution = os.listdir(refpath)
	
	for i in range(len(solution)):
		basename = solution[i].split('.')[0]
		ref = open(refpath+solution[i],'r')
		sol = open(solpath+basename+'.sol','r')
		
		idum = ref.readline()
		nref = int(ref.readline())
		idum = ref.readline()
		
		idum = sol.readline()
		nsol = int(sol.readline())
		idum = sol.readline()
		
		if(nref != nsol):
			res.write('La longueur des solution est non conforme.\n')
		else:
			dsum   = 1.0
			dscale = 0.0
			for j in range(nref):
				dabsx = fabs(float(ref.readline()) - float(sol.readline()))
				if(dabsx != 0.0):
					if(dscale < dabsx):
						dsum   = 1.0 + dsum*(dscale/dabsx)*(dscale/dabsx)
						dscale = dabsx
					else:
						dsum   = dsum + (dabsx/dscale)*(dabsx/dscale)
			norm = dscale*sqrt(dsum)
			res.write('La distance entre les ' + basename + ' est ' + str(norm) + '.\n')
			
		ref.close()
		sol.close()
		
# On efface les solutions 
	os.system('rm -rf ' + solpath)
		

# Programme principal
def DarylTestMain():

	#os.remove('compare.res')
	NSProblem  = ['poisplan', 'poisplanflux', 'poisplanheat', 'pois2fluidsDGP1', 'pois2fluidsDGP2']
	NSEquation = ['stokes'  , 'stokes'      , 'stokes'      , 'stokes'         , 'stokes'     ]
	
	MXProblem  = ['ampere' , 'ampereflux']
	MXEquation = ['maxwell', 'maxwell'   ]
	
	problem  = []
	equation = []
	
	if(rules.NAVIER_STOKES == 1):
		problem  = problem  + NSProblem
		equation = equation + NSEquation
		
	if(rules.MAXWELL == 1):
		problem  = problem  + MXProblem
		equation = equation + MXEquation
	
	res = open('compare.res','w')
	
	for i in range(len(problem)):
		CompileProblem(problem[i], equation[i])
		SolveProblem(problem[i])
		
		command = 'cd ' + problem[i] + '; make purge; rm -f Daryl.*'
		os.system(command)
		
		res.write('Problem test : ' + problem[i] +'\n')
		CompareProblemSolution(problem[i], res)
		res.write('\n')
		
	res.close()
	
	return 0

# On lance le tout
DarylTestMain()