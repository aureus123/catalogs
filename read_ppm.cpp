
/*
 * READ_PPM - Lee catálogo PPM
 * Made in 2024 by Daniel E. Severin
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "read_dm.h"
#include "read_ppm.h"
#include "misc.h"
#include "trig.h"

/* Para uso de la libreria WCS: */
#define WCS_J2000 1 /* J2000(FK5) right ascension and declination */
#define WCS_B1950 2 /* B1950(FK4) right ascension and declination */
extern "C" void wcsconp(int sys1, int sys2, double eq1, double eq2, double ep1, double ep2,
             double *dtheta, double *dphi, double *ptheta, double *pphi);
//SYNOPSIS:   wcsconp(sys1, sys2, eq1, eq2, ep1, ep2, dtheta, dphi, ptheta, pphi)
//  int     sys1;   /* Input coordinate system (J2000, B1950, ECLIPTIC, GALACTIC) */
//  int     sys2;   /* Output coordinate system (J2000, B1950, ECLIPTIC, GALACTIC) */
//  double  eq1;    /* Input equinox (default of sys1 if 0.0) */
//  double  eq2;    /* Output equinox (default of sys2 if 0.0) */
//  double  ep1;    /* Input Besselian epoch in years (for proper motion) */
//  double  ep2;    /* Output Besselian epoch in years (for proper motion) */
//  double  *dtheta; /* Right ascension in degrees: Input in sys1, returned in sys2 */
//  double  *dphi;  /* Declination in degrees: Input in sys1, returned in sys2 */
//  double  *ptheta; /* Right ascension proper motion in RA degrees/year: Input in sys1, returned in sys2 */
//  double  *pphi;  /* Declination proper motion in Dec degrees/year: Input in sys1, returned in sys2 */

static struct PPMstar_struct PPMstar[MAXPPMSTAR];
static int PPMstars = 0;

static int polarDistByIndex[181];

/* Identificaciones PPM -> HD que el propio PPM no trae (ver cat/ppm_hd.csv y
 * gen_ppm_hd.py).  El campo HD de PPM viene vacío en 248279 de sus 468861
 * filas, y en las 275 del suplemento de estrellas brillantes (400001-400321)
 * viene vacío siempre; como writePPMCrossEntry proyecta a HD por ese campo,
 * un blanco ahí borra la estrella de todos los cross_*_hd.csv.  La tabla se
 * lee ordenada por PPM y sólo se consulta cuando el campo está vacío. */
#define MAXPPMHD 4096
static int ppmHDref[MAXPPMHD], ppmHDhd[MAXPPMHD];
static int ppmHDcount = 0;

/*
 * readPPMHD - lee cat/ppm_hd.csv (opcional: si no está, no se completa nada)
 */
static void readPPMHD()
{
    char buffer[1024];

    ppmHDcount = 0;
    FILE *stream = fopen("cat/ppm_hd.csv", "rt");
    if (stream == NULL) {
        printf("Warning: cat/ppm_hd.csv not found, PPM stars without HD stay without HD.\n");
        return;
    }
    while (fgets(buffer, 1023, stream) != NULL) {
        if (buffer[0] == '#' || buffer[0] == 'p') continue;   /* comentario o encabezado */
        int ppmRef = 0, hdRef = 0;
        if (sscanf(buffer, "%d,%d", &ppmRef, &hdRef) != 2) continue;
        if (ppmRef <= 0 || hdRef <= 0) continue;
        if (ppmHDcount == MAXPPMHD) bye("Maximum amount of PPM-HD entries reached!\n");
        if (ppmHDcount > 0 && ppmRef <= ppmHDref[ppmHDcount - 1]) {
            bye("cat/ppm_hd.csv must be sorted by PPM number, without repeats!\n");
        }
        ppmHDref[ppmHDcount] = ppmRef;
        ppmHDhd[ppmHDcount] = hdRef;
        ppmHDcount++;
    }
    fclose(stream);
}

/*
 * findPPMHD - busca el HD de una PPM en la tabla, o 0 si no está
 */
static int findPPMHD(int ppmRef)
{
    int lo = 0, hi = ppmHDcount - 1;
    while (lo <= hi) {
        int mid = (lo + hi) / 2;
        if (ppmHDref[mid] == ppmRef) return ppmHDhd[mid];
        if (ppmHDref[mid] < ppmRef) lo = mid + 1;
        else hi = mid - 1;
    }
    return 0;
}

/*
 * getPPMstars - devuelve la cantidad de estrellas de PPM leidas
 */
int getPPMStars()
{
    return PPMstars;
}

/*
 * getPPMstruct - devuelve la estructura PPM
 */
struct PPMstar_struct *getPPMStruct()
{
    return &PPMstar[0];
}

/*
 * revise - revisa si mas de una estrella PPM se condice con una de DM
 */
bool revise(int ppmIndex) {
    int dmIndex = PPMstar[ppmIndex].dmIndex;
    bool warning = false;
    for (int i = 0; i < PPMstars; i++) {
      if (i == ppmIndex) continue;
      if (PPMstar[i].dmIndex == dmIndex) {
        if (PPMstar[i].discard) {
          printf("     Note: Also associated to discarded PPM %d (dist = %.1f arcsec).\n", PPMstar[i].ppmRef, PPMstar[i].dist);
        } else {
          printf("     Warning: Also associated to PPM %d (dist = %.1f arcsec).\n", PPMstar[i].ppmRef, PPMstar[i].dist);
          warning = true;
        }
      }
    }
    return warning;
}

/*
 * read_ppm - lee base de datos PPM
 *
   Bytes  Format  Units   Label    Explanations
   2-  7   I6     ---     PPM     *Designation of the star
  10- 18   A9     ---     DM      *Durchmusterung, BD or CD (10-12 decl., 13-17 number, 18 component [AB])
  20- 23   F4.1   mag     Mag     *Magnitude, Visual if Flag5 is 'V' (except 400001-400321 which is always visual)
  25- 26   A2     ---     Sp      *Spectral type
  28- 29   I2     h       RAh      Right Ascension for the Equinox=J2000.0 and
                                   Epoch=J2000.0, on the system of FK5
  31- 32   I2     min     RAm      Right Ascension J2000 (minutes)
  34- 39   F6.3   s       RAs      Right Ascension J2000 (seconds)
      42   A1     ---     DE-      Declination J2000 (sign)
  43- 44   I2     deg     DEd      Declination for the equinox and epoch
                                   J2000.0, on the system of FK5
  46- 47   I2     arcmin  DEm      Declination J2000 (minutes)
  49- 53   F5.2   arcsec  DEs      Declination J2000 (seconds)
  56- 62   F7.4   s/yr    pmRA    *Proper motion in RA, J2000
  64- 69   F6.3 arcsec/yr pmDE    *Proper motion in DE, J2000
  71- 72   I2     ---     Npos    *Number of individual positions used
  74- 75   I2     10mas   e_RA    *Mean error of RA
  77- 78   I2     10mas   e_DE    *Mean error of DE
  80- 83   F4.1   mas/yr  e_pmRA  *Mean error of pmRA
  85- 88   F4.1   mas/yr  e_pmDE  *Mean error of pmDE
  90- 94   F5.2   yr    EpRA-1900 *Weighted mean epoch, RA and pmRA
  96-100   F5.2   yr    EpDE-1900 *Weighted mean epoch, DE and pmDE
 102-107   I6     ---     SAO      [1/258997]? SAO Designation
 109-114   I6     ---     HD       [1/359083]? Henry Draper Designation
 117-125   A9     ---     CPD      Cape Photographic Durchmusterung Designation
     127   A1     ---     Flag1   *'P' - problem, 'C' - comment
     128   A1     ---     Flag2   *'D' - double star
     129   A1     ---     Flag3   *    - not used
     130   A1     ---     Flag4   *'F' - member of FK5
     131   A1     ---     Flag5   *'R' - remark, 'V' - V Mag (CPC-2)
--------------------------------------------------------------------------------
Note on PPM:
  Designation of the star in PPM South starting with No. 181732,
  see chapter 3 of the author's description file "desc.txt".
Note on DM:
  Designation of the star in the Bonner Durchmusterung (for zones from
  -02 to -22 degrees) or in the Cordoba Durchmusterung (zones -23 to
  -89 degrees).
Note on Mag and Sp:
  See chapter 3 of description file "desc.txt".
Note on pmRA:
  Proper motion in right ascension for epoch and equinox J2000.0,
  on the system of FK5 given in seconds of time per Julian year.
Note on pmDE:
  Proper motion in Declination for epoch and equinox J2000.0,
  on the system of FK5 given in seconds of arc per Julian year.
Note on Npos:
  Number of individual published positions used for the
  derivation of the position and proper motion given.
Note on e_RA:
  Mean error of right ascension at the mean epoch of right ascension EpRA,
  multiplied by the cosine of declination, given in units of 0.01
  seconds of arc.
Note on e_DE:
  Mean error of declination at the mean epoch of declination EpDE, given
  in units of 0.01 seconds of arc.
Note on e_pmRA:
  Mean error of the proper motion in right ascension, multiplied by
  the cosine of declination, given in units of 0.001 seconds of arc
  per Julian year.
Note on e_pmDE:
  mean error of the proper motion in declination given in units of
  0.001 seconds of arc per Julian year
Note on EpRA-1900:
  Weighted mean epoch of the measured positions used for the
  derivation of RA and pmRA, given in years since 1900.0.
Note on EpDE-1900:
  Weighted mean epoch of the measured positions used for the
  derivation of DE and pmDE, given in years since 1900.0.
Note on Flag1:
  P - problem case, preferably not to be used as astrometric reference star.
  C - a critical comment is given in the List of Critical Comments.
      Not to be used as astrometric reference star.
Note on Flag2:
  D - double star, preferably not to be used as astrometric reference star.
Note on Flag3:
  Not used, void for consistency with PPM (north).
Note on Flag4:
  F - member of FK5, mostly bright stars, original FK5 data are given.
Note on Flag5:
  R - a remark is given in the List of Remarks on Individual Stars.
  V - the magnitude is a photographic V magnitude copied from CPC-2.
 *
 * si useDurch = true, lee la identificacion cruzada con Durchmusterung y
 *   sino lee todo el catálogo PPM sin la identificación a BD/CD
 * si discard_north = true, descarta el hemisferio norte (en J2000)
 * si discard_south = true, descarta el hemisferio sur (en J2000)
 * (para CD) si allSky = true, de -22 al polo sur; si es false, hasta -31 inclusive
 */
void readPPM(bool useDurch, bool allSky, bool discard_north, bool discard_south, double targetYear)
{
    FILE *stream;
    char buffer[1024];
    char cell[256];
    char dmString[14];

    int DMstars = getDMStars();
    struct DMstar_struct *DMstar = getDMStruct();

    readPPMHD();

    stream = fopen("cat/ppm.txt", "rt");
    if (stream == NULL) {
        perror("Cannot read ppm.txt");
        exit(1);
    }

    PPMstars = 0;
    while (fgets(buffer, 1023, stream) != NULL) {
      dmString[0] = 0;

      readField(buffer, cell, 42, 1);
      bool signPPM = (cell[0] == '-');
      if (signPPM) {
        if (discard_south) continue;
      } else {
        if (discard_north) continue;
      }

      bool zoneSign;
      int declRef, numRef;

      readField(buffer, cell, 10, 1);
      if (cell[0] == '+' || cell[0] == '-') {
        zoneSign = (cell[0] == '-');
        readField(buffer, cell, 11, 2);
        int declRefAbs = atoi(cell);
        readField(buffer, cell, 13, 5);
        numRef = atoi(cell);
        if (numRef == 0) {
          bye("Error in DM numRef!");
        }
        char durchCatalog = 'B';
        if (zoneSign) {
          // South hemisphere
          if (declRefAbs > 22) durchCatalog = 'C';
          else if (declRefAbs > 1) durchCatalog = 'S';
        }

        snprintf(dmString, 14, "%cD %s%d°%d", durchCatalog, zoneSign ? "-" : "+", declRefAbs, numRef);

        if (useDurch) {
          if (isCD()) {
            /* para CD: de -23 hasta el polo sur, excepto que allSky=false en cuyo es el 1er. volumen */
            if (!zoneSign) continue;
            if (declRefAbs < 23) continue;
            if (!allSky && declRefAbs > 31) continue;
          } else {
            /* para BD: entre -01 y +19 */
            if (declRefAbs > 19 && !zoneSign) continue;
            if (declRefAbs > 1 && zoneSign) continue;
          }
          declRef = zoneSign ? -declRefAbs : declRefAbs;
        }
      } else {
        if (useDurch) continue;
      }

      /* lee identificacion PPM */
      readField(buffer, cell, 2, 6);
      int ppmRef = atoi(cell);

      /* lee ascension recta J2000 */
      readField(buffer, cell, 28, 2);
      double RA = atof(cell);
      readField(buffer, cell, 31, 2);
      RA += atof(cell)/60.0;
      readField(buffer, cell, 34, 6);
      RA += atof(cell)/3600.0;
      RA *= 15.0; /* conversion horas a grados */

      /* lee declinacion J2000 */
      readField(buffer, cell, 43, 2);
      double Decl = atof(cell);
      readField(buffer, cell, 46, 2);
      Decl += atof(cell)/60.0;
      readField(buffer, cell, 49, 5);
      Decl += atof(cell)/3600.0;
      if (signPPM) Decl = -Decl; /* incorpora signo negativo en caso de ser necesario */

      /* lee mov. propio en asc. recta */
      readField(buffer, cell, 56, 7);
      double pmRA = atof(cell);
      pmRA /= 240; /* conversion de s/yr a grados/yr (juliano) */
      
      /* lee mov. propio en declinacion */
      readField(buffer, cell, 64, 6);
      double pmDecl = atof(cell);
      pmDecl /= 3600; /* conversion de arcsec/yr a grados/yr (juliano) */

      /* convierte coordenadas al Siglo XIX: como hay que introducir la epoca besseliana de J2000, usamos la formula de SOFA:
        * B = 1900 + (2451545 - 2415020.31352) / 365.242198781 = 2000.001278 */
      double RAtarget = RA;
      double Decltarget = Decl;
      wcsconp(WCS_J2000, WCS_B1950, 0.0, targetYear, 2000.001278, targetYear, &RAtarget, &Decltarget, &pmRA, &pmDecl);

      /* calcula coordenadas rectangulares (segun el catálogo destino) */
      double x, y, z;
      sph2rec(RAtarget, Decltarget, &x, &y, &z);

      /* lee magnitud (si Flag5 != 'V' la magnitud es fotografica o hay una remark --> poner 0.0) */
      double vmag = 0.0;
      readField(buffer, cell, 131, 1);
      if (cell[0] == 'V' || (ppmRef >= 400001 && ppmRef <= 400321)) {
          readField(buffer, cell, 20, 4);
          vmag = atof(cell);
          if (fabs(vmag) < 0.00001) vmag = 0.1; // workaround para evitar confusión con estrellas sin magnitud
      }

      /* lee si la estrella es "problematica" */
      char problem = 0;
      readField(buffer, cell, 127, 1);
      if (cell[0] == 'P' || cell[0] == 'C') problem = 1;
      readField(buffer, cell, 128, 1);
      if (cell[0] == 'D') problem = 1;

      int dmIndex = -1;
      double minDistance = HUGE_NUMBER;
      if (useDurch) {
        /* lee el numero DM y busca la estrella asociada en DM
        * en caso de haber más de una, escoger la de menor distancia */
        int i = getDMindex(zoneSign, declRef, numRef);
        while (i != -1) {
          double dist = 3600.0 * calcAngularDistance(x, y, z, DMstar[i].x, DMstar[i].y, DMstar[i].z);
          if (minDistance > dist) {
            dmIndex = i;
            minDistance = dist;
          }
          i = DMstar[i].next;
        }
        if (dmIndex == -1) {
          printf("Star %s not found (corresponding to PPM %d). Discarding PPM star.\n", dmString, ppmRef);
          continue;
        }

        /* asocia la DM a la PPM mas cercana */
        if (DMstar[dmIndex].catIndex == -1) {
          DMstar[dmIndex].catIndex = PPMstars;
        } else {
          /* ya hay otra PPM con misma DM asociada */
          int previousPPMIndex = DMstar[dmIndex].catIndex;
          if (minDistance < PPMstar[previousPPMIndex].dist) {
            //printf("PPM %d is removed because PPM %d is nearer to same %s\n", PPMstar[previousPPMIndex].ppmRef, ppmRef, dmString);
            PPMstar[previousPPMIndex].discard = true;
            DMstar[dmIndex].catIndex = PPMstars;
          } else {
            //printf("PPM %d is removed because PPM %d is nearer to same %s\n", ppmRef, PPMstar[previousPPMIndex].ppmRef, dmString);
            continue;
          }
        }
      }

      /* lee otras designaciones */
      readFieldSanitized(buffer, cell, 102, 6);
      int saoRef = atoi(cell);
      readFieldSanitized(buffer, cell, 109, 6);
      int hdRef = atoi(cell);
      /* el catálogo manda: sólo se completan los blancos, nunca se corrige */
      if (hdRef == 0) hdRef = findPPMHD(ppmRef);

      /* la almacena en memoria */
      if (PPMstars == MAXPPMSTAR) bye("Maximum amount reached!\n");
      PPMstar[PPMstars].ppmRef = ppmRef;
      PPMstar[PPMstars].discard = false;
      PPMstar[PPMstars].polarDist = Decltarget + 90.0;
      PPMstar[PPMstars].vmag = vmag;
      PPMstar[PPMstars].problem = problem;
      PPMstar[PPMstars].dmIndex = dmIndex;
      strncpy(PPMstar[PPMstars].dmString, dmString, 14);
      PPMstar[PPMstars].x = x;
      PPMstar[PPMstars].y = y;
      PPMstar[PPMstars].z = z;
      PPMstar[PPMstars].dist = minDistance;
      PPMstar[PPMstars].saoRef = saoRef;
      PPMstar[PPMstars].hdRef = hdRef;

      /* proxima estrella */
      PPMstars++;
    }
    printf("Stars read from PPM: %d\n", PPMstars);
    fclose(stream);
}

int comp(const void *a, const void *b) {
  struct PPMstar_struct *first = (PPMstar_struct*)a;
  struct PPMstar_struct *second = (PPMstar_struct*)b;

  /* orden ascendente de las distancias polares */
  if (first->polarDist < second->polarDist) return -1;
  if (first->polarDist > second->polarDist) return 1;
  return 0;
}

/*
 * sortPPM - ordena las estrellas PPM por declinación para acceso más rápido
 * Nota: leer PPM en ambos hemisferios (discard_north = discard_south = false).
 */
void sortPPM() {
  /* ordenas las estrellas */
  qsort(PPMstar, PPMstars, sizeof(PPMstar_struct), comp);

  /* genera indices */
  int currentPolarDist = -1;
  for (int i = 0; i < PPMstars; i++) {
    int polarDist = (int) floor(PPMstar[i].polarDist);
    if (polarDist > currentPolarDist) {
      currentPolarDist = polarDist;
      polarDistByIndex[polarDist] = i;
      //printf("Polar dist = %d, index = %d\n", polarDist, i);
    }
  }
  polarDistByIndex[180] = PPMstars;
}

/* 
 * findPPMByCoordinates - busca la estrella PPM más cercana
 * Aquí (x, y, z) son las coord rectangulares en el año target.
 * También se pasa la declinación target para acelerar la búsqueda.
 * Se compara el coseno de la distancia (calcCosDistance) y sólo para la elegida se calcula
 * la distancia con calcAngularDistance.
 * minDistanceOutput debe ser una cota de la distancia a buscar.
 * El resultado se almacena en (ppmIndexOutput, minDistanceOutput).
 */
void findPPMByCoordinates(double x, double y, double z, double decl, int *ppmIndexOutput, double *minDistanceOutput) {
  int ppmIndex = -1;
  double maxCos = arcsecToCosDistance(*minDistanceOutput);
  
  if (PPMstars > 0) {
    decl += 90.0; // convertimos a distancia polar

    int firstPolar = (int) floor(decl - 0.2);
    if (firstPolar < 0) firstPolar = 0;
    int firstIndex = polarDistByIndex[firstPolar];
    int secondPolar = (int) ceil(decl + 0.2);
    if (secondPolar > 180) secondPolar = 180;
    int secondIndex = polarDistByIndex[secondPolar];

    //printf("Polar = %.2f (decl = %.2f), firstIndex = %d, secondIndex = %d\n", decl, decl-90.0, firstIndex, secondIndex);

    for (int i = firstIndex; i < secondIndex; i++) {
      double cosdist = calcCosDistance(x, y, z, PPMstar[i].x, PPMstar[i].y, PPMstar[i].z);
      if (cosdist > maxCos) {
        ppmIndex = i;
        maxCos = cosdist;
      }
    }
  }
  *ppmIndexOutput = ppmIndex;
  if (ppmIndex != -1) *minDistanceOutput = 3600.0 * calcAngularDistance(x, y, z, PPMstar[ppmIndex].x, PPMstar[ppmIndex].y, PPMstar[ppmIndex].z);
}

/*
 * writePPMCrossEntry - escribe identificaciones cruzadas de PPM, SAO y HD en archivos CSV
 */
void writePPMCrossEntry(FILE *crossPPMStream, FILE *crossSAOStream, FILE *crossHDStream,
        char *catName, struct PPMstar_struct *star, double vmag, double minDistance) {
    char name[20];
    snprintf(name, 20, "PPM %d", star->ppmRef);
    writeCrossEntry(crossPPMStream, catName, name, vmag, minDistance);
    if (star->saoRef > 0) {
        snprintf(name, 20, "SAO %d", star->saoRef);
        writeCrossEntry(crossSAOStream, catName, name, vmag, minDistance);
    }
    if (star->hdRef > 0) {
        snprintf(name, 20, "HD %d", star->hdRef);
        writeCrossEntry(crossHDStream, catName, name, vmag, minDistance);
    }
}
