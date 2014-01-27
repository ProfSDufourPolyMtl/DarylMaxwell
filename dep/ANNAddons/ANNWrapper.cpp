#include <fstream>
#include <iostream>
#include <cmath>
#include <ANN/ANN.h>
#include <ANN/ANNWrapper.h>

using namespace std;
//====================================================================//
//                                                                    //
//====================================================================//
void signed_dist_(int* nbISO, double* ISO, int* nbGEO, double* GEO, double* sigma, int* err)
{
// Variables standard
      int                           i;

// Variables de ANN
      ANNpointArray                 ISOPts;
      ANNpoint                      GEOPt;
      ANNidxArray                   nnIdx;
      ANNdistArray                  dist; 
      ANNkd_tree*                   kdTree;

// Codes d'erreurs
      enum {OK, FAILURE, EMPTYISO, EMPTYNODE}; 

// Verifications de la dimension et des tailles
      *err = OK;
      if(*nbISO < 1) {*err = EMPTYISO; return;}
      if(*nbGEO < 1) {*err = EMPTYNODE; return;}

// Allocations
      ISOPts = annAllocPts(*nbISO, 3); 
      GEOPt  = annAllocPt(3);
      nnIdx  = new ANNidx[1];
      dist   = new ANNdist[1];

// Chargement du fichier contenant les coordonnees de l'iso F = iso
      for(i = 0; i < *nbISO; i++)
      {
         ISOPts[i][0] = ISO[i*3];
         ISOPts[i][1] = ISO[i*3+1];
         ISOPts[i][2] = ISO[i*3+2];
      }

// Construction de l'arbre de recherche de ANN
      kdTree = new ANNkd_tree(ISOPts, *nbISO, 3);

// Construction de la fonction distance
      for(i = 0; i < *nbGEO; i++)
      {
         GEOPt[0] = GEO[i*3];
         GEOPt[1] = GEO[i*3+1];
         GEOPt[2] = GEO[i*3+2];
         
// Recherche du plus proche voisin
         kdTree->annkSearch(GEOPt, 1, nnIdx, dist, 0.0);

// Initialisation de la fonction distance au point n
         sigma[i] = sqrt(dist[0]);
      }

// EN ATTENDANT DE FAIRE LA GESTION D'ERREUR
      *err = OK;

// Desallocation de la memoire
      delete [] nnIdx; 
      delete [] dist;
      delete kdTree;

      annDeallocPts(ISOPts);
      annDeallocPt(GEOPt);
      annClose();

      return;
}
//====================================================================//
//                                                                    //
//====================================================================//
void neighbor_list_(int* nbLOC, double* LOC, int* nbGEO, double* GEO, int* Neighbor, int* err)
{
// Variables standard
      int                           i;

// Variables de ANN
      ANNpointArray                 GEOPts;
      ANNpoint                      LOCPt;
      ANNidxArray                   nnIdx;
      ANNdistArray                  dist; 
      ANNkd_tree*                   kdTree;

// Codes d'erreurs
      enum {OK, FAILURE, EMPTYLOC, EMPTYGEO}; 

// Verifications de la dimension et des tailles
      *err = OK;
      if(*nbLOC < 1) {*err = EMPTYLOC; return;}
      if(*nbGEO < 1) {*err = EMPTYGEO; return;}

// Allocations
      GEOPts = annAllocPts(*nbGEO, 3); 
      LOCPt  = annAllocPt(3);
      nnIdx  = new ANNidx[1];
      dist   = new ANNdist[1];

// Chargement du fichier contenant les coordonnees de l'iso F = iso
      for(i = 0; i < *nbGEO; i++)
      {
         GEOPts[i][0] = GEO[i*3];
         GEOPts[i][1] = GEO[i*3+1];
         GEOPts[i][2] = GEO[i*3+2];
      }

// Construction de l'arbre de recherche de ANN
      kdTree = new ANNkd_tree(GEOPts, *nbGEO, 3);

// Construction de la liste des voisins
      for(i = 0; i < *nbLOC; i++)
      {
         LOCPt[0] = LOC[i*3];
         LOCPt[1] = LOC[i*3+1];
         LOCPt[2] = LOC[i*3+2];
// Recherche du plus proche voisin
            kdTree->annkSearch(LOCPt, 1, nnIdx, dist, 0.0);

            Neighbor[i] = nnIdx[0]+1;
      }

// EN ATTENDANT DE FAIRE LA GESTION D'ERREUR
      *err = OK;

// Desallocation de la memoire
      delete [] nnIdx; 
      delete [] dist;
      delete kdTree;

      annDeallocPt(LOCPt);
      annDeallocPts(GEOPts);
      annClose();

      return;
}
//====================================================================//
//                                                                    //
//====================================================================//
