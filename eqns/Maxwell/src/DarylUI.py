#!/usr/bin/python
# -*- coding: utf-8 -*-
#
# INTERFACE CONSOLE POUR Daryl3D
# Version 1
# Auteur : Roland Rivard 2013
#
# Cette interface a pour objectif de permettre une ecriture 
# facile des fichier .data necessaire a la definition d'un 
# probleme pour le code Daryl3D.
#
# REMARQUE:
# Cette interface est construite sur les bases de 
# Urwid BigText example program
#    Copyright (C) 2004-2007  Ian Ward
#
#

import sys
import urwid
import urwid.raw_display
import rules

Blank = urwid.Divider()
BlankTitle = urwid.Text( [('important',"")])
#========================================================================================#
#                                                                                        #
#========================================================================================#
class DarylDisplay:
# SELECTION DES COULEUR DE L'INTERFACE
	palette1 = [
		('body',         'white',      'black', 'standout'),
		('header',       'white',      'light blue',   'bold'),
		('footer',       'white',      'light blue',  'bold'),
		('subtitle',       'white',      'black',  'bold'),
		('important','dark blue','black',('standout','underline')),
		('warning','dark red','black',('standout','underline')),
		('button normal', 'white',      'black', 'standout'),
		('button select', 'white',      'black'),
		('button disabled','light gray','black'),
		('disabled','light gray','black'),
		('edit',         'white',      'black')
		]

        palette2 = [
                ('body',         'black',      'light gray', 'standout'),
                ('header',       'white',      'dark blue',   'bold'),
                ('footer',       'white',      'dark blue',  'bold'),
		('subtitle',       'white',      'light gray',  'bold'),
                ('important','dark blue','light gray',('standout','underline')),
                ('warning','dark red','light gray',('standout','underline')),
                ('button normal', 'black',      'light gray', 'standout'),
                ('button select', 'black',      'light gray'),
                ('button disabled','dark gray','light gray'),
                ('disabled','dark gray','light gray'),
                ('edit',         'black',      'light gray')
                ]

	palette = palette2
		
# FONCTION POUR LA CREATION DE BOUTTON RADIO ACTIFS ET INACTIFS
	def create_radio_button(self, group, label, state, fn):
		w = urwid.RadioButton(group, label, state, on_state_change=fn)
		w = urwid.AttrWrap(w, 'button normal', 'button select')
		return w

	def create_disabled_radio_button(self, label):
		w = urwid.Text("( ) " + label + " (a venir)")
		w = urwid.AttrWrap(w, 'button disabled')
		return w
	
# GESTION DES EVENEMENTS DES BOUTONS RADIOS
	def set_equations_event(self, rb, state):
		if state:
			if rb.get_label().trim().upper() == 'MAXWELL':
				self.equations = 'MXE'
			else:
				self.equations = 'MXE'
		
	def set_elType_event(self, rb, state):
		if state:
			self.elType = rb.get_label()
			
	def set_problem_event(self, rb, state):
		if state:
			self.problem = rb.get_label()
			
	def set_mixed_event(self, rb, state):
		if state:
			self.mixed = '.true.'
		else:
			self.mixed = '.false.'
			
	def set_regularized_event(self, rb, state):
		if state:
			self.regularized = '.true.'
		else:
			self.regularized = '.false.'
			
	def set_unsteady_event(self, rb, state):
		if state:
			self.unsteady = '.true.'
		else:
			self.unsteady = '.false.'
		
	def set_TimeScheme_event(self, rb, state):
		if state:
			self.TimeScheme = rb.get_label()
			
	def set_bdfoption_event(self, rb, state):
		if state:
			if rb.get_label().upper() == 'STANDARD':
				self.adapt     = '.FALSE.'
				self.dtRestart = '.FALSE.'
			elif rb.get_label().upper() == 'ADAPTATIF':
				self.adapt     = '.TRUE.'
				self.dtRestart = '.FALSE.'
			else:
				self.adapt     = '.TRUE.'
				self.dtRestart = '.TRUE.'
			
	def set_LPrecond_event(self, rb, state):
		if state:
			self.LPrecond = '.true.'
		else:
			self.LPrecond = '.false.'
			
	def set_RPrecond_event(self, rb, state):
		if state:
			self.RPrecond = '.true.'
		else:
			self.RPrecond = '.false.'
				
	def set_LPType_event(self, rb, state):
		if state:
			self.LPType = rb.get_label()
			
	def set_RPType_event(self, rb, state):
		if state:
			self.RPType = rb.get_label()

        def set_Reordering_event(self, rb, state):
                if state:
                        self.Reordering = '.true.'
                else:
                        self.Reordering = '.false.'
                        
	def set_PrintCurlH_event(self, rb, state):
                if state:
                        self.PrintCurlH = '.true.'
                else:
                        self.PrintCurlH = '.false.'
                        
	def set_PrintB_event(self, rb, state):
                if state:
                        self.PrintB = '.true.'
                else:
                        self.PrintB = '.false.'
                        
	def set_PrintMaterial_event(self, rb, state):
                if state:
                        self.PrintMaterial = '.true.'
                else:
                        self.PrintMaterial = '.false.'

	def set_PrintLosses_event(self, rb, state):
                if state:
                        self.PrintLosses = '.true.'
                else:
                        self.PrintLosses = '.false.'
			
	def set_solver_event(self, rb, state):
		if state:
			self.solver = rb.get_label().strip().upper()
			if(self.solver.upper() == 'PDS' or self.solver.upper() == 'UMF'):
				self.krylov    = '.false.'
				self.pkrylov   = '.false.'
				self.LPrecond  = '.false.'
				self.RPrecond  = '.false.'
				
			elif(self.solver.upper() == 'CG' or self.solver.upper() == 'MINRES' or self.solver.upper() == 'SYMMLQ'):
				self.krylov    = '.true.'
				self.pkrylov   = '.false.'
				self.LPrecond  = '.false.'
				self.RPrecond  = '.false.'
				
			elif(self.solver.upper() == 'PCG' or self.solver.upper() == 'PMINRES' or self.solver.upper() == 'PSYMMLQ'):
				self.krylov    = '.false.'
				self.pkrylov   = '.true.'
				self.LPrecond  = '.false.'
				self.RPrecond  = '.false.'
			
			elif(self.solver.upper() == 'PBICGSTAB' or self.solver.upper() == 'PTFQMR' or self.solver.upper() == 'PCGS'
			or self.solver.upper() == 'PBICG' or self.solver.upper() == 'PBICGSTAB2'
			or self.solver.upper() == 'PQMR' or self.solver.upper() == 'PGMRES' or self.solver.upper() == 'PGCR'):
				self.krylov    = '.false.'
				self.pkrylov   = '.true.'
				
			else:
				self.krylov    = '.true.'
				self.pkrylov   = '.false.'
			
# CREATION D'UN ESPACE D'EDITION
	def create_edit(self, label, text, fn):
		w = urwid.Edit(label, text)
		urwid.connect_signal(w, 'change', fn)
		fn(w, text)
		w = urwid.AttrWrap(w, 'edit')
		return w
	
# FONCTIONS POUR LA GESTION DES EVENEMENTS DANS UNE ZONE D'EDITION DONNEE
	def edit_filename_event(self, w, text):
		self.dataFilename = text

	def edit_epsilon_event(self, w, text):
		self.epsilon = text
		
	def edit_du_event(self, w, text):
		self.dU = text
	
	def edit_order_event(self, w, text):
		self.order = text
		
	def edit_dt_event(self, w, text):
		self.dt = text
		
	def edit_ratio0_event(self, w, text):
		self.ratio0 = text
		
	def edit_dtRtol_event(self, w, text):
		self.dtRtol = text
		
	def edit_dtAtol_event(self, w, text):
		self.dtAtol = text
		
	def edit_nbTimeStep_event(self, w, text):
		self.nbTimeStep = text
		
	def edit_atol_event(self, w, text):
		self.atol = text
		
	def edit_rtol_event(self, w, text):
		self.rtol = text
		
	def edit_maxTol_event(self, w, text):
		self.maxTol = text
		
	def edit_duTol_event(self, w, text):
		self.duTol = text
		
	def edit_resTol_event(self, w, text):
		self.resTol = text
		
	def edit_Maxfil_event(self, w, text):
		self.Maxfil = text
		
	def edit_maxPicard_event(self, w, text):
		self.maxPicard = text
		
	def edit_maxNewton_event(self, w, text):
		self.maxNewton = text
                
        def edit_precdeg_event(self, w, text):
                self.precdeg = text
	
                
# INITIALISATION DU CONTENU DU FICHIER DATA
	def initDataFile(self):
		self.dataFilename   = ''
		self.equations      = 'MXE'
		self.elType         = 'N1-P1'
		self.problem        = 'VECT_EDDY_CURRENT'
		self.thermic        = '.false.'
		self.unsteady       = '.false.'
		self.mixed          = '.true.'
		self.regularized    = '.false.'
		self.epsilon        = '1.0d-6'
		self.solver         = 'PDS'
		self.krylov         = '.false.'
		self.pkrylov        = '.false.'
		self.LPrecond       = '.false.'
		self.LPType         = 'ILUO'
		self.RPrecond       = '.false.'
		self.RPType         = 'ILUO'
		self.Reordering     = '.false.'
		self.Maxfil         = '5'
		self.atol           = '1.0d-7'
		self.rtol           = '1.0d-6'
		self.maxTol         = '1.0d-1'
		self.maxPicard      = '15'
		self.maxNewton      = '10'
		self.duTol          = '1.0d-5'
		self.resTol         = '1.0d-6'
		self.du             = '1.0d-6'
		self.precdeg        = '7'
		self.TimeScheme     = 'BDF'
		self.order          = '2'
		self.adapt          = '.false.'
		self.dtRestart      = '.false.'
		self.dt             = '1.0d-1'
		self.ratio0         = '0.2d0'
		self.dtRtol         = '0.0d0'
		self.dtAtol         = '1.0d-3'
		self.nbTimeStep     = '10'
		self.PrintCurlH     = '.false.'
		self.PrintB         = '.false.'
		self.PrintMaterial  = '.false.'
		self.PrintLosses    = '.false.'
		self.Print5         = '.false.'
		self.Print6         = '.false.'
		self.Print7         = '.false.'
		self.Print8         = '.false.'
		self.Print9         = '.false.'
		self.Print10        = '.false.'
		self.Print11        = '.false.'
		self.Print12        = '.false.'
		
		self.elType_buttons       = []
		self.problem_buttons      = []
                self.pression_buttons     = []
		#self.thermic_buttons      = []
		self.unsteady_buttons     = []
		self.TimeScheme_buttons = []
		self.solver_buttons       = []
		self.LPrecond_buttons     = []
		self.LPType_buttons       = []
		self.RPrecond_buttons     = []
		self.RPType_buttons       = []
		self.Reordering_buttons   = []
		
# CHARGEMENT D'UN FICHIER DATA EN ENTREE
	def loadDataFile(self, filename):
		dataFile = open(filename+'.data', "r")
		self.dataFilename   = filename
		self.equations      = dataFile.readline().replace ( "\n", "" )
		self.elType         = dataFile.readline().replace ( "\n", "" )
		self.problem        = dataFile.readline().replace ( "\n", "" )
		self.thermic        = dataFile.readline().replace ( "\n", "" )
		self.unsteady       = dataFile.readline().replace ( "\n", "" )
		self.mixed          = dataFile.readline().replace ( "\n", "" )
                self.regularized    = dataFile.readline().replace ( "\n", "" )
                self.epsilon        = dataFile.readline().replace ( "\n", "" )
		self.solver         = dataFile.readline().replace ( "\n", "" )
		self.krylov         = dataFile.readline().replace ( "\n", "" )
		self.pkrylov        = dataFile.readline().replace ( "\n", "" )
		self.LPrecond       = dataFile.readline().replace ( "\n", "" )
		self.LPType         = dataFile.readline().replace ( "\n", "" )
		self.RPrecond       = dataFile.readline().replace ( "\n", "" )
		self.RPType         = dataFile.readline().replace ( "\n", "" )
		self.Reordering     = dataFile.readline().replace ( "\n", "" )
		self.Maxfil         = dataFile.readline().replace ( "\n", "" )
		self.atol           = dataFile.readline().replace ( "\n", "" )
		self.rtol           = dataFile.readline().replace ( "\n", "" )
		self.maxTol         = dataFile.readline().replace ( "\n", "" )
		self.maxPicard      = dataFile.readline().replace ( "\n", "" )
		self.maxNewton      = dataFile.readline().replace ( "\n", "" )
		self.duTol          = dataFile.readline().replace ( "\n", "" )
		self.resTol         = dataFile.readline().replace ( "\n", "" )
		self.du             = dataFile.readline().replace ( "\n", "" )
		self.precdeg        = dataFile.readline().replace ( "\n", "" )		
		self.TimeScheme     = dataFile.readline().replace ( "\n", "" )
		self.order          = dataFile.readline().replace ( "\n", "" )
		self.adapt          = dataFile.readline().replace ( "\n", "" )
		self.dtRestart      = dataFile.readline().replace ( "\n", "" )
		self.dt             = dataFile.readline().replace ( "\n", "" )
		self.ratio0         = dataFile.readline().replace ( "\n", "" )
		self.dtRtol         = dataFile.readline().replace ( "\n", "" )
		self.dtAtol         = dataFile.readline().replace ( "\n", "" )
		self.nbTimeStep     = dataFile.readline().replace ( "\n", "" )
		self.PrintCurlH     = dataFile.readline().replace ( "\n", "" )
		self.PrintB         = dataFile.readline().replace ( "\n", "" )
		self.PrintMaterial  = dataFile.readline().replace ( "\n", "" )
		self.PrintLosses    = dataFile.readline().replace ( "\n", "" )
		self.Print5         = dataFile.readline().replace ( "\n", "" )
		self.Print6         = dataFile.readline().replace ( "\n", "" )
		self.Print7         = dataFile.readline().replace ( "\n", "" )
		self.Print8         = dataFile.readline().replace ( "\n", "" )
		self.Print9         = dataFile.readline().replace ( "\n", "" )
		self.Print10        = dataFile.readline().replace ( "\n", "" )
		self.Print11        = dataFile.readline().replace ( "\n", "" )
		self.Print12        = dataFile.readline().replace ( "\n", "" )
		
		dataFile.close()
		
		self.elType_buttons       = []
		self.problem_buttons      = []
                self.pression_buttons     = []
		#self.thermic_buttons      = []
		self.unsteady_buttons     = []
		self.TimeScheme_buttons = []
		self.solver_buttons       = []
		self.LPrecond_buttons     = []
		self.LPType_buttons       = []
		self.RPrecond_buttons     = []
		self.RPType_buttons       = []
		self.Reordering_buttons   = []
			
# IMPRESSION DU FICHIER DATA
	def printDataFile(self):
		if(self.dataFilename == ''):
			self.dataFilename = 'default'
			
		dataFile = open(self.dataFilename+'.data', "w")
		dataFile.write(self.equations.strip().upper()+'\n')
		dataFile.write(self.elType.strip().upper()+'\n')
		dataFile.write(self.problem.strip().upper()+'\n')
		dataFile.write(self.thermic.strip()+'\n')
		dataFile.write(self.unsteady.strip()+'\n')
		dataFile.write(self.mixed.strip()+'\n')
                dataFile.write(self.regularized.strip()+'\n')
                dataFile.write(self.epsilon.strip()+'\n')
		dataFile.write(self.solver.strip()+'\n')
		dataFile.write(self.krylov.strip()+'\n')
		dataFile.write(self.pkrylov.strip()+'\n')
		dataFile.write(self.LPrecond+'\n')
		dataFile.write(self.LPType.strip().upper()+'\n')
		dataFile.write(self.RPrecond.strip()+'\n')
		dataFile.write(self.RPType.strip().upper()+'\n')
		dataFile.write(self.Reordering.strip()+'\n')
		dataFile.write(self.Maxfil.strip()+'\n')
		dataFile.write(self.atol.strip()+'\n')
		dataFile.write(self.rtol.strip()+'\n')
		dataFile.write(self.maxTol.strip()+'\n')
		dataFile.write(self.maxPicard.strip()+'\n')
		dataFile.write(self.maxNewton.strip()+'\n')
		dataFile.write(self.duTol.strip()+'\n')
		dataFile.write(self.resTol.strip()+'\n')
		dataFile.write(self.du.strip()+'\n')
		dataFile.write(self.precdeg.strip()+'\n')		
		dataFile.write(self.TimeScheme.strip().upper()+'\n')
		dataFile.write(self.order.strip()+'\n')
		dataFile.write(self.adapt.strip()+'\n')
		dataFile.write(self.dtRestart.strip()+'\n')
		dataFile.write(self.dt.strip()+'\n')
		dataFile.write(self.ratio0.strip()+'\n')
		dataFile.write(self.dtRtol.strip()+'\n')
		dataFile.write(self.dtAtol.strip()+'\n')
		dataFile.write(self.nbTimeStep.strip()+'\n')
		dataFile.write(self.PrintCurlH.strip().upper()+'\n') 
		dataFile.write(self.PrintB.strip().upper()+'\n')     
		dataFile.write(self.PrintMaterial.strip().upper()+'\n')     
		dataFile.write(self.PrintLosses.strip().upper()+'\n')
		dataFile.write(self.Print5.strip().upper()+'\n')     
		dataFile.write(self.Print6.strip().upper()+'\n')     
		dataFile.write(self.Print7.strip().upper()+'\n')     
		dataFile.write(self.Print8.strip().upper()+'\n')     
		dataFile.write(self.Print9.strip().upper()+'\n')     
		dataFile.write(self.Print10.strip().upper()+'\n')    
		dataFile.write(self.Print11.strip().upper()+'\n')    
		dataFile.write(self.Print12.strip().upper()+'\n')    
                dataFile.write('END\n')
		dataFile.close()
			
# IMPRESSION D'UN FICHIER DATA AVEC LES OPTIONS PAR DEFAUT
	def printDefault(self):
		self.initDataFile()
		self.printDataFile()
		
# CHOIX DU TYPE D'ELEMENT
	def elType_Option(self):
		ELTYPE = []
		elTypeTitle=urwid.Text( [('subtitle',"TYPE D'ELEMENT")])
		
		#elType1 = self.create_radio_button(ELTYPE, 'P1B-P1-P1', self.elType=='P1B-P1-P1', self.set_elType_event)
		#self.elType_buttons.append( elType1 )
		
		#elType2 = self.create_radio_button(ELTYPE, 'P1-P1-P1', self.elType=='P1-P1-P1', self.set_elType_event)
		#self.elType_buttons.append( elType2 )
                
                #elType3 = self.create_radio_button(ELTYPE, 'H2-P1-P1', self.elType=='H2-P1-P1', self.set_elType_event)
                #self.elType_buttons.append( elType3 )
		
		#elType4 = self.create_radio_button(ELTYPE, 'P2-P1-P1', self.elType=='P2-P1-P1', self.set_elType_event)
		#self.elType_buttons.append( elType4 )
		
		#elType5 = self.create_radio_button(ELTYPE, 'P1P-P0-P1', self.elType=='P1P-P0-P1', self.set_elType_event)
		#self.elType_buttons.append( elType5 )
		
		#elType6 = self.create_radio_button(ELTYPE, 'P2P-P1-P1', self.elType=='P2P-P1-P1', self.set_elType_event)
		#self.elType_buttons.append( elType6 )
		
		elType7 = self.create_radio_button(ELTYPE, 'N1-P1', self.elType=='N1-P1', self.set_elType_event)
		self.elType_buttons.append( elType7 )
		
		pile1 = urwid.Pile([elTypeTitle, elType7],focus_item=1)
		#pile2 = urwid.Pile([BlankTitle, elType4])
		#pile3 = urwid.Pile([BlankTitle, elType7])
		
		elType = urwid.Columns([pile1, Blank, Blank],0, focus_column=0)
		
		return elType
		
# CHOIX DU PROBLEME 
	def equations_Option(self):
		EQUATIONS=[]
		equationsTitle=urwid.Text( [('subtitle',"SYSTEME D'EQUATIONS")])
		maxwell=self.create_radio_button(EQUATIONS, 'MAXWELL', self.equations=='MXE', self.set_equations_event)
		self.problem_buttons.append( maxwell )
		
		pile1     = urwid.Pile([equationsTitle, maxwell], focus_item=1)
		equations = urwid.Columns([pile1, Blank, Blank], 0, focus_column=0)
		
		return equations
		
	def problem_Option(self):
		PROBLEM=[]
		problemTitle=urwid.Text( [('subtitle',"PROBLEME A RESOUDRE")])
		#problemNEC = self.create_radio_button(PROBLEM, 'NODAL_EDDY_CURRENT', self.problem=='NODAL_EDDY_CURRENT', self.set_problem_event)
		#self.problem_buttons.append( problemNEC )
		
		problemVEC = self.create_radio_button(PROBLEM, 'VECT_EDDY_CURRENT', self.problem=='VECT_EDDY_CURRENT', self.set_problem_event)
		self.problem_buttons.append( problemVEC )
				
		#pile1   = urwid.Pile([problemTitle, problemNEC, problemVEC], focus_item=1)
		pile1   = urwid.Pile([problemTitle, problemVEC], focus_item=1)

		problem = urwid.Columns([pile1, Blank, Blank], 0, focus_column=0)
		
		return problem       
	
	def formulation_Option(self):
		formulationTitle=urwid.Text( [('subtitle',"FORMULATION")])
		mixed=urwid.CheckBox("Mixte", self.mixed.upper()=='.TRUE.', False,on_state_change=self.set_mixed_event)
		#mixed=urwid.AttrWrap(mixed, 'important', 'important')
		
		regularized=urwid.CheckBox("Regularisee", self.regularized.upper()=='.TRUE.', False,on_state_change=self.set_regularized_event)
		#regularized=urwid.AttrWrap(regularized, 'important', 'important')
		
		epsilon = self.create_edit("epsilon : ", self.epsilon, self.edit_epsilon_event)
		
		pile1   = urwid.Pile([formulationTitle, mixed, regularized], focus_item=1)
		pile2   = urwid.Pile([BlankTitle, BlankTitle, epsilon], focus_item=2)
		
		formulation = urwid.Columns([pile1, pile2, Blank], 0, focus_column=0)
		
		return formulation
	
# ACTIVATION DE L'INTEGRATION EN TEMPS ET CHOIS DES SCHEMAS
	def unsteady_Option(self):
		UNSTEADY     = []
		TIMESCHEME = []
		BDFOPTION = []
		unsteady=urwid.CheckBox("REGIME TRANSITOIRE", self.unsteady.upper()=='.TRUE.', False,
		on_state_change=self.set_unsteady_event)
		unsteady=urwid.AttrWrap(unsteady, 'important', 'important')
		
		dt         = self.create_edit("dt         : ", self.dt, self.edit_dt_event)
		ratio0     = self.create_edit("ratio0     : ", self.ratio0, self.edit_ratio0_event)
		dtRtol     = self.create_edit("dtRtol     : ", self.dtRtol, self.edit_dtRtol_event)
		dtAtol     = self.create_edit("dtAtol     : ", self.dtAtol, self.edit_dtAtol_event)
		nbTimeStep = self.create_edit("nbTimeStep : ", self.nbTimeStep, self.edit_nbTimeStep_event)
		
		TimeSchemeTitle=urwid.Text( [('important',"SCHEMA")])
		
		TimeScheme1 = self.create_radio_button(TIMESCHEME, 'BDF', self.TimeScheme.upper()=='BDF',
		self.set_TimeScheme_event)
		self.TimeScheme_buttons.append( TimeScheme1 )
		
		OptionTitle=urwid.Text( [('important',"OPTIONS DU SCHEMA")])
		
		order = self.create_edit("Ordre (1 a 6) : ", self.order, self.edit_order_event)
		
		standard = self.create_radio_button(BDFOPTION, 'Standard', self.adapt.upper()=='.FALSE.' and self.dtRestart.upper()=='.FALSE.', self.set_bdfoption_event)
		self.unsteady_buttons.append( standard )
		
		adapt = self.create_radio_button(BDFOPTION, 'Adaptatif', self.adapt.upper()=='.TRUE.' and self.dtRestart.upper()=='.FALSE.', self.set_bdfoption_event)
		self.unsteady_buttons.append( adapt )
		
		dtRestart = self.create_radio_button(BDFOPTION, 'Adaptatif avec redemarrage', self.dtRestart.upper()=='.TRUE.' and self.dtRestart.upper()=='.TRUE.', self.set_bdfoption_event)
		self.unsteady_buttons.append( adapt )
		
		pile1 = urwid.Pile([unsteady,dt,ratio0,dtRtol,dtAtol,nbTimeStep], focus_item=0)
		pile2 = urwid.Pile([TimeSchemeTitle, TimeScheme1], focus_item=1)
		pile3 = urwid.Pile([OptionTitle, order, standard, adapt, dtRestart], focus_item=1)

		unsteady = urwid.Columns([pile1, pile2, pile3], 0, focus_column=0)
		
		return unsteady
	
	def Diff_Int_Option(self):
		
		DiffTitle = urwid.Text( [('important',"DERIVATION")])
		du        = self.create_edit("du         : ", self.du, self.edit_du_event)
		
		IntTitle = urwid.Text( [('important',"INTEGRATION")])
                PRECDEG  = self.create_edit("Degre de precision : ", self.precdeg, self.edit_precdeg_event)		
		
		pile1 = urwid.Pile([DiffTitle, du], focus_item=1)
		pile2 = urwid.Pile([IntTitle, PRECDEG], focus_item=1)
		
		DiffIntData = urwid.Columns([pile1, pile2, Blank], 0, focus_column=0) 
		return DiffIntData

	
# SELECTION DU SOLVEUR LINEAIRE
	def solver_Option(self):
		SOLVER=[]
		
		direct    = urwid.Text( [('important',"METHODES DIRTECTES")])
		krylov    = urwid.Text( [('important',"METHODES DE KRYLOV")])
		projeted  = urwid.Text( [('important',"METHODES PROJETEES")])
		
		PDS = self.create_radio_button(SOLVER, 'PDS', self.solver.upper()=='PDS', self.set_solver_event)
		self.solver_buttons.append( PDS )
		
		UMF = self.create_radio_button(SOLVER, 'UMF', self.solver.upper()=='UMF', self.set_solver_event)
		self.solver_buttons.append( UMF )
				
		CG = self.create_radio_button(SOLVER, 'CG', self.solver.upper()=='CG', self.set_solver_event)
		self.solver_buttons.append( CG )
		
		MINRES = self.create_radio_button(SOLVER, 'MINRES', self.solver.upper()=='MINRES', self.set_solver_event)
		self.solver_buttons.append( MINRES )
		
		SYMMLQ = self.create_radio_button(SOLVER, 'SYMMLQ', self.solver.upper()=='SYMMLQ', self.set_solver_event)
		self.solver_buttons.append( SYMMLQ )
		
		CGNR = self.create_radio_button(SOLVER, 'CGNR', self.solver.upper()=='CGNR', self.set_solver_event)
		CGNR = urwid.AttrWrap(CGNR, 'button normal', 'button select')
		self.solver_buttons.append( CGNR )
		
		CGNE = self.create_radio_button(SOLVER, 'CGNE', self.solver.upper()=='CGNE', self.set_solver_event)
		self.solver_buttons.append( CGNE )
		
		CGS = self.create_radio_button(SOLVER, 'CGS', self.solver.upper()=='CGS', self.set_solver_event)
		self.solver_buttons.append( CGS )
		
		BICG = self.create_radio_button(SOLVER, 'BICG', self.solver.upper()=='BICG', self.set_solver_event)
		self.solver_buttons.append( BICG )
		
		BICGSTAB = self.create_radio_button(SOLVER, 'BICGSTAB', self.solver.upper()=='BICGSTAB', 
		self.set_solver_event)
		self.solver_buttons.append( BICGSTAB )
		
		BICGSTAB2 = self.create_radio_button(SOLVER, 'BICGSTAB2', self.solver.upper()=='BICGSTAB2', 
		self.set_solver_event)
		self.solver_buttons.append( BICGSTAB2 )
		
		QMR = self.create_radio_button(SOLVER, 'QMR', self.solver.upper()=='QMR', self.set_solver_event)
		self.solver_buttons.append( QMR )
		
		TFQMR = self.create_radio_button(SOLVER, 'TFQMR', self.solver.upper()=='TFQMR', self.set_solver_event)
		self.solver_buttons.append( TFQMR )
		
		GMRES = self.create_radio_button(SOLVER, 'GMRES', self.solver.upper()=='GMRES', self.set_solver_event)
		self.solver_buttons.append( GMRES )
                
                GCR = self.create_radio_button(SOLVER, 'GCR', self.solver.upper()=='GCR', self.set_solver_event)
                self.solver_buttons.append( GCR )
		
		DYNAMIC = self.create_radio_button(SOLVER, 'DYNAMIC', self.solver.upper()=='DYNAMIC', 
		self.set_solver_event)
		self.solver_buttons.append( DYNAMIC )
		
		PBICGSTAB = self.create_radio_button(SOLVER, 'PBICGSTAB', self.solver.upper()=='PBICGSTAB', 
		self.set_solver_event)
		self.solver_buttons.append( PBICGSTAB )
		
		PTFQMR = self.create_radio_button(SOLVER, 'PTFQMR', self.solver.upper()=='PTFQMR', self.set_solver_event)
		self.solver_buttons.append( PTFQMR )
		
		PCGS = self.create_radio_button(SOLVER, 'PCGS', self.solver.upper()=='PCGS', self.set_solver_event)
		self.solver_buttons.append( PCGS )
		
		PBICGSTAB2 = self.create_radio_button(SOLVER, 'PBICGSTAB2', self.solver.upper()=='PBICGSTAB2', 
		self.set_solver_event)
		self.solver_buttons.append( PBICGSTAB2 )
		
		PQMR = self.create_radio_button(SOLVER, 'PQMR', self.solver.upper()=='PQMR', self.set_solver_event)
		self.solver_buttons.append( PQMR )
		
		PBICG = self.create_radio_button(SOLVER, 'PBICG', self.solver.upper()=='PBICG', self.set_solver_event)
		self.solver_buttons.append(PBICG  )
		
		PCG = self.create_radio_button(SOLVER, 'PCG', self.solver.upper()=='PCG', self.set_solver_event)
		self.solver_buttons.append( PCG )
		
		PMINRES = self.create_radio_button(SOLVER, 'PMINRES', self.solver.upper()=='PMINRES', self.set_solver_event)
		self.solver_buttons.append( PMINRES )
		
		PSYMMLQ = self.create_radio_button(SOLVER, 'PSYMMLQ', self.solver.upper()=='PSYMMLQ', self.set_solver_event)
		self.solver_buttons.append( PSYMMLQ )
		
		PGCR = self.create_radio_button(SOLVER, 'PGCR', self.solver.upper()=='PGCR', self.set_solver_event)
		self.solver_buttons.append( PGCR )
		
		PGMRES = self.create_radio_button(SOLVER, 'PGMRES', self.solver.upper()=='PGMRES', self.set_solver_event)
		self.solver_buttons.append( PGMRES )
		
		if(rules.PARDISO_MKL == 1 or rules.PARDISO_PRJ ==1):
			pile1 = urwid.Pile([direct, PDS, UMF], focus_item=1)
		else:
			pile1 = urwid.Pile([direct, UMF], focus_item=1)
			
		pile2 = urwid.Pile([krylov, CG, MINRES, SYMMLQ, CGS, BICG, BICGSTAB, BICGSTAB2, QMR, TFQMR, GMRES, GCR], focus_item=1)
		pile3 = urwid.Pile([projeted, PCG, PMINRES, PSYMMLQ, PCGS, PBICG, PBICGSTAB, PBICGSTAB2, PQMR, PTFQMR, PGMRES, PGCR], focus_item=1)                      
		if(rules.PROJ_KRYLOV == 1 and rules.HSL == 1):
			solver = urwid.Columns([pile1, pile2, pile3],0, focus_column=0)
		else:
			solver = urwid.Columns([pile1, pile2, Blank],0, focus_column=0)
			
		
		return solver
	
# ACTIVATION ET CHOIX DES PRECONDITIONNEURS ET PARAMETRE POUR LES SOLVEURS LINEAIRE/NON-LINEAIRE
	def precond_Option(self):
		LPRECOND = []
		RPRECOND = []
		LPrecond=urwid.CheckBox("PRECONDITIONNEUR A GAUCHE", self.LPrecond.upper()=='.TRUE.', False,
		on_state_change=self.set_LPrecond_event)
		LPrecond=urwid.AttrWrap(LPrecond, 'important', 'important')
		
		RPrecond=urwid.CheckBox("PRECONDITIONNEUR A DROITE", self.RPrecond.upper()=='.TRUE.', False,
		on_state_change=self.set_RPrecond_event)
		RPrecond=urwid.AttrWrap(RPrecond, 'important', 'important')
		
		Reordering=urwid.CheckBox("REORDONNEMENT DES INDICES", self.Reordering.upper()=='.TRUE.', False,
		on_state_change=self.set_Reordering_event)
		Reordering=urwid.AttrWrap(Reordering, 'important', 'important')
		
		LPType1 = self.create_radio_button(LPRECOND, 'ILUO', self.LPType.upper()=='ILUO', self.set_LPType_event)
		self.solver_buttons.append( LPType1 )
		
		LPType2 = self.create_radio_button(LPRECOND, 'MILUP', self.LPType.upper()=='MILUP', self.set_LPType_event)
		self.solver_buttons.append( LPType2 )
		
		RPType1 = self.create_radio_button(RPRECOND, 'ILUO', self.RPType.upper()=='ILUO', self.set_RPType_event)
		self.solver_buttons.append( RPType1 )
		
		RPType2 = self.create_radio_button(RPRECOND, 'MILUP', self.RPType.upper()=='MILUP', self.set_RPType_event)
		self.solver_buttons.append( RPType2 )
		
		pile1 = urwid.Pile([LPrecond, LPType1, LPType2], focus_item=0)
		pile2 = urwid.Pile([RPrecond, RPType1, RPType2], focus_item=0)
		pile3 = urwid.Pile([Reordering], focus_item=0)
		precondData = urwid.Columns([pile1, pile2, pile3],0, focus_column=0)
		
		return precondData
        
        def parameter_Option(self):
          
                tolerance  = urwid.Text( [('important',"Tolerances")])
                iteration  = urwid.Text( [('important',"Nombre d'iterations Picards/Newton")])
                ILUP       = urwid.Text( [('important',"Largeur de bande maximale pour MILUP")])
                
                Parameter     = urwid.Text( [('subtitle',"PARAMETRES DES SOLVERS")])
                atol          = self.create_edit("atol          : ", self.atol, self.edit_atol_event)
                rtol          = self.create_edit("rtol          : ", self.rtol, self.edit_rtol_event)
                maxTol        = self.create_edit("maxTol        : ", self.maxTol, self.edit_maxTol_event)
                duTol         = self.create_edit("duTol         : ", self.duTol, self.edit_duTol_event)
                resTol        = self.create_edit("resTol        : ", self.resTol, self.edit_resTol_event)
                Maxfil        = self.create_edit("Maxfil        : ", self.Maxfil, self.edit_Maxfil_event)
                maxPicard     = self.create_edit("maxPicard     : ", self.maxPicard, self.edit_maxPicard_event)
                maxNewton     = self.create_edit("maxNewton     : ", self.maxNewton, self.edit_maxNewton_event)
                
                pile1 = urwid.Pile([Parameter, tolerance, atol, rtol, maxTol, duTol, resTol], focus_item=2)
                pile2 = urwid.Pile([BlankTitle, iteration, maxPicard, maxNewton], focus_item=2)
                pile3 = urwid.Pile([BlankTitle, ILUP, Maxfil], focus_item=2)
                parameterData = urwid.Columns([pile1, pile2, pile3],0, focus_column=0)
                
                return parameterData
	
# CHOIX DU FORMAT D'IMPRESSION ET DE SORTIE
	def print_Option(self):
		
		PrintCurlH=urwid.CheckBox("CurlH", self.PrintCurlH.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintCurlH_event)
		PrintCurlH=urwid.AttrWrap(PrintCurlH, 'important', 'important')
		
		PrintB=urwid.CheckBox("B", self.PrintB.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintB_event)
		PrintB=urwid.AttrWrap(PrintB, 'important', 'important')
		
		PrintMaterial=urwid.CheckBox("Material", self.PrintMaterial.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintMaterial_event)
		PrintMaterial=urwid.AttrWrap(PrintMaterial, 'important', 'important')
		
		PrintLosses=urwid.CheckBox("Losses", self.PrintLosses.upper()=='.TRUE.', False,
		on_state_change=self.set_PrintLosses_event)
		PrintLosses=urwid.AttrWrap(PrintLosses, 'important', 'important')
		
		pile1 = urwid.Pile([PrintCurlH, PrintB, PrintMaterial, PrintLosses],focus_item=0)
		printOption = urwid.Columns([pile1, Blank, Blank], 0, focus_column=0)
		
		return printOption
		
# CONSTRICTION DE L'INTERFACE
	def setup_view(self):
		lst = []
		filename = self.create_edit(" Nom du fichier (sans extension) : ", self.dataFilename, 
		self.edit_filename_event)
		filename  = urwid.Padding( filename,'left')
		lst.append(filename)
		lst.append(urwid.Divider())
		
		elType  = self.elType_Option()
		lst.append(elType)
		lst.append(urwid.Divider())
		
		equations  = self.equations_Option()
		lst.append(equations)
		lst.append(urwid.Divider())
		
		problem  = self.problem_Option()
		lst.append(problem)
		lst.append(urwid.Divider())
		
		formulation  = self.formulation_Option()
		lst.append(formulation)
		
		unsteady  = self.unsteady_Option()
		lst.append(urwid.Divider())
		lst.append(unsteady)
			
		DiffInt = urwid.Text("DIFFERENTIATION ET INTEGRATION NUMERIQUE", align='left')
		DiffInt = urwid.AttrWrap(DiffInt, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(DiffInt)
		
		DiffIntData = self.Diff_Int_Option()
		lst.append(DiffIntData)
		
		solverChoice = urwid.Text("SOLVERS LINEAIRE ET NON-LINEAIRE", align='left')
		solverChoice = urwid.AttrWrap(solverChoice, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(solverChoice)
		
		solver = self.solver_Option()
		lst.append(solver)
		
		precondData = self.precond_Option()
		lst.append(urwid.Divider())
		lst.append(precondData)
                
                parameterData = self.parameter_Option()
                lst.append(urwid.Divider())
                lst.append(parameterData)
                
                printOptionText = urwid.Text("OPTIONS D'IMPRESSION", align='left')
		printOptionText = urwid.AttrWrap(printOptionText, 'subtitle')
		lst.append(urwid.Divider())
		lst.append(printOptionText)
		printOption = self.print_Option()
		lst.append(printOption)
			
		bdy = urwid.ListBox(urwid.SimpleListWalker(lst))
		
		# Frame
		bdy = urwid.AttrWrap(bdy, 'body')
		hdr = urwid.Text("Daryl3D", align='center')
		hdr = urwid.AttrWrap(hdr, 'header')
		ftr = urwid.Text("F5 [Sauvegarder]        F8 [Sauvegarder et Quitter]        Esc [Quitter]", align='center')
		ftr = urwid.AttrWrap(ftr, 'footer')
		bdy = urwid.Frame(header=hdr, body=bdy, footer=ftr)

		return bdy

# LE MAIN
	def main(self,filename):
		if(filename == ''):
			self.initDataFile()
		else:
			try:
				FileIn = open(filename.strip()+'.data','r')
			except:
				self.initDataFile()
				self.dataFilename = filename.strip()
			else:
				FileIn.close()
				self.loadDataFile(filename)
			
		self.ui = urwid.raw_display.Screen()
		self.ui.register_palette(self.palette)
		self.ui.set_input_timeouts(5.0)
		self.view = self.setup_view()
		self.ui.run_wrapper(self.run)
		
	
	def run(self):
		self.ui.set_mouse_tracking()
		size = self.ui.get_cols_rows()
		show_exit = False
		do_exit = False
		while True:
                        canvas = self.view.render(size, focus=True)
                        
			self.ui.draw_screen(size, canvas)
			if do_exit:
				break
				
			keys = self.ui.get_input()
				
			#if show_exit:
				#if 'y' in keys or 'Y' in keys:
					#do_exit = True
				#show_exit = False
				#continue

			self.handle_input(size, keys)
			if 'window resize' in keys:
				size = self.ui.get_cols_rows()
			if 'f5' in keys:
				self.printDataFile()
			if 'f8' in keys:
				self.printDataFile()
				return
                        elif 'esc' in keys:
                                return
	
	def handle_input(self, size, keys):
		for k in keys:
			if urwid.is_mouse_event(k):
				event, button, col, row = k
				self.view.mouse_event( size, event, 
					button, col, row, focus=True )
			elif k != 'window resize':
				self.view.keypress( size, k )

def DarylUIMain():
	nargc = 0
	args  = sys.argv[1:]
	nbArgs = len(args)
	
	if(nbArgs == 0):
		filename = ''
	elif(nbArgs == 1):
		currArg = args[0]
		currArg = currArg.split('.')
		length  = len(currArg)
		
		if(currArg[length-1] != 'data'):
			print args[0]
			print 'Format de fichier non supporte.'
			return 1
		
		filename = currArg[0]
	else:
		print "\nERREUR : Trop de parametres en entrees\n"
		return 1
	
	DarylDisplay().main(filename)
	return 0
	
if '__main__'==__name__:
	DarylUIMain()
