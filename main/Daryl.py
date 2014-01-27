#!/usr/bin/python
# -*- coding: utf-8 -*-
import os
import sys
import time
import DarylUI

def RootDir():
	return './'
	#return str(os.getenv('Daryl_DIR'))+'/Daryl3D_SEQ/'
	
#========================================================================================#
#                                                                                        #
#========================================================================================#
def Help():
	print ""
	print "UTILISATION :" 
	print "\t$(DarylBIN)/Daryl.py fichier.data fichier.mesh"
	print "\t$(DarylBIN)/Daryl.py fichier.data fichier.mesh fichier.sol"
	print "\nREMARQUE:"
	print "$(DarylBIN)/Daryl.py est equivalent a python $(DarylBIN)/Daryl.py" 
	print ""
#========================================================================================#
#                                                                                        #
#========================================================================================#	
def solve(dataFile, meshFile, solFile, linker):
	root = RootDir()
	
# VERIFICATION DE L'EXISTENCE DES FICHIERS EN ENTREE
	try:
		FileIn = open(dataFile,'r')
	except IOError:
		OutPutMessage = "\n\nImpossible d'ouvrir le fichier " + dataFile + ".\n\n"
		print OutPutMessage
		sys.exit()
	FileIn.close()
	
	try:
		FileIn = open(meshFile,'r')
	except IOError:
		OutPutMessage = "\n\nImpossible d'ouvrir le fichier " + meshFile + ".\n\n"
		print OutPutMessage
		sys.exit()
	FileIn.close()
	
	if(solFile != ''):
		try:
			FileIn = open(solFile,'r')
		except IOError:
			OutPutMessage = "\n\nImpossible d'ouvrir le fichier " + solFile + ".\n\n"
		        print OutPutMessage
		        sys.exit()
		FileIn.close()
		
# CREATION DES LIENS SIMBOLIQUES VERS LES FICHIERS NECESSAIRES A L'EXECUTION
	command = linker + dataFile + ' Daryl.data'
	os.system(command)
	
	command = linker + meshFile + ' Daryl.mesh'
	os.system(command)
		
	if(solFile != ''):
		command = linker + solFile + ' Daryl.sol'
		os.system(command)
	else:
		os.system('echo "-1" > Daryl.sol')
		
                
        #command = linker + root + 'quad/Quadrature1D.dat' + ' Quadrature1D.dat'
        #os.system(command)
		
	#command = linker + root + 'quad/Quadrature2D.dat' + ' Quadrature2D.dat'
	#os.system(command)

        #command = linker + root + 'quad/Quadrature3D.dat' + ' Quadrature3D.dat'
        #os.system(command)
		
# LANCEMENT DE Daryl
	#command = root+'bin/Daryl.exe'
        command = 'export LANG=C; '+root+'bin/Daryl.exe'
	
	try:	
		os.system(command)
	except ValueError:
		print "Erreur lors de l'execution de Daryl."
		
	os.system('rm -f Daryl.data Daryl.mesh Daryl.sol >> /dev/null')
#========================================================================================#
#                                                                                        #
#========================================================================================#
def DarylMain():
	nargc = 0
	args  = sys.argv[1:]
	nbArgs = len(args)
	dataFile = ''
	meshFile = ''
	solFile  = ''

# VERIFICATION DE LA PRESENCE D'ARGUMENT
	if ( nbArgs == 0):
		print "\nERREUR : Aucun fichier en entree\n"
		Help()
		return 

# IMPRIMER L'AIDE SI DEMANDEE
	if(args[0].strip().lower() == 'help'):
		Help()
		return

# LANCER LE GENERATEUR DE FICHIER DATA SI DEMANDE
	if(args[0].strip().lower() == 'data'):
		DarylUI.DarylDisplay().main('')
		return
	
	if(args[0].strip().lower() == 'default'):
		DarylUI.DarylDisplay().printDefault()
		return
		
	if(args[0].strip().lower() == 'test'):
		print "A venir!!!"
		return
		
	
# DEBUT DU TEST SUR LA VALIDITEE DES EXTENSIONS
	if(nbArgs >= 1):
		currArg = args[0]
		currArg = currArg.split('.')
		length  = len(currArg)

		if(length < 2 ):
			print "ERREUR : Le premier fichier en entree possede pas d'extension"
			return
		else:
			if(currArg[length-1] ==  'data'):
				dataFile = args[0]
				Prefix = currArg[0]
				#linker  = 'ln -sf '
				linker = 'cp '
				
				if(nbArgs == 1):
					DarylUI.DarylDisplay().main(currArg[0].strip())
					return
				
				if(nbArgs >= 2):
					currArg = args[1]
					currArg = currArg.split('.')
					Prefix  = currArg[0]
					length  = len(currArg)
					
					if(currArg[length-1] != 'mesh'):
						print args[1]
						print 'Format de fichier de maillage non supporte.'
						print 'Le fichier de maillage doit etre de format mesh.'
						return 1
					else:
						meshFile = args[1]
					
				if(nbArgs == 3):
					currArg = args[2]
					currArg = currArg.split('.')
					length  = len(currArg)
					
					if(currArg[length-1] == 'sol'):
						solFile = args[2]
					
					else:
						print args[2]
						print 'Format de fichier de soluiton non supporte.'
						print 'Le fichier de solution doit etre de format sol.'
						return 1
					
				solve(dataFile, meshFile, solFile, linker)
				
			else:
				print args[0]
				print "Format de fichier d'enrtee non supporte."
				print "Format de fichier d'entree doit etre de format data."
				return 1
	return 0
#========================================================================================#
#                                                                                        #
#========================================================================================#
# On lance le tout :-)
DarylMain()
#========================================================================================#
#                                                                                        #
#========================================================================================#
