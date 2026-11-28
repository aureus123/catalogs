/*
 * FIND_GSC - Search in the Guide Star Catalogue (GSC 1.1/1.2)
 * Made in 2025 by Daniel E. Severin (partially created by Cursor AI)
 *
 * GSC support is compiled only when WITH_GSC is defined. The Makefile defines
 * it (together with GSC_DIR, the absolute path of the gsc folder) when the
 * GSC catalog is found in gsc/bin/regions.bin. Without WITH_GSC, findGSCStar
 * always returns false and the tools work without GSC searches.
 *
 * With WITH_GSC, two implementations are selected with the #define below:
 *   GSC_DIRECT - reads the compressed GSC region files directly and keeps
 *                the decoded regions cached in memory (fast, default)
 *   GSC_TOOL   - calls the external "gsc" tool through popen (slow: ~10 ms
 *                per query)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include "find_gsc.h"
#include "trig.h"
#include "misc.h"

#define GSC_DIRECT
// #define GSC_TOOL

#if defined(WITH_GSC) && (defined(GSC_DIRECT) == defined(GSC_TOOL))
#error "Define exactly one of GSC_DIRECT or GSC_TOOL"
#endif

#if defined(WITH_GSC) && !defined(GSC_DIR)
#error "GSC_DIR (absolute path of the gsc folder) must be defined together with WITH_GSC"
#endif

static char gscId[16];
static double dist;

/*
 * getGSCId - returns the last found GSC identifier
 */
const char* getGSCId() {
    return gscId;
}

/*
 * getDist - returns the distance to the last found GSC star in arcseconds
 */
double getDist() {
    return dist;
}

#ifdef WITH_GSC

/*
 * gscPath - builds the path GSC_DIR/<rel>
 */
static void gscPath(char *path, size_t size, const char *rel) {
    snprintf(path, size, "%s%s", GSC_DIR, rel);
}

#endif /* WITH_GSC */

#if defined(WITH_GSC) && defined(GSC_DIRECT)

#define GSC_SCALE 3600000.0   /* units of regions.bin: 1/3600000 degree */
#define GSC_RECLEN 12         /* bytes of a packed GSC record */

struct GSCregion {
    int nr;                   /* region number (1..9537) */
    double ra1, ra2;          /* RA bounds in degrees */
    double dec1, dec2;        /* Decl bounds in degrees */
    bool loaded;
    int nstars;
    int *id;                  /* star number in the region */
    double *x, *y, *z;        /* J2000 unit vectors */
};

static GSCregion *regions = nullptr;
static int nregions = 0;

static int readBigEndian32(const unsigned char *p) {
    return (int) (((unsigned int) p[0] << 24) | ((unsigned int) p[1] << 16) |
                  ((unsigned int) p[2] << 8) | (unsigned int) p[3]);
}

/*
 * loadRegionIndex - reads gsc/bin/regions.bin (big-endian records of 6 ints:
 * nr, nobj, alf1, alf2, dec1, dec2; dec is offset by +90 degrees)
 */
static void loadRegionIndex() {
    char path[512];
    gscPath(path, sizeof(path), "/bin/regions.bin");
    FILE *f = fopen(path, "rb");
    if (f == nullptr) {
        perror(path);
        exit(1);
    }
    fseek(f, 0L, SEEK_END);
    long size = ftell(f);
    fseek(f, 0L, SEEK_SET);
    unsigned char *buf = (unsigned char *) malloc(size);
    if (buf == nullptr || fread(buf, 1, size, f) != (size_t) size) bye("Error: cannot read GSC regions.bin\n");
    fclose(f);

    nregions = size / 24;
    regions = (GSCregion *) calloc(nregions, sizeof(GSCregion));
    for (int i = 0; i < nregions; i++) {
        const unsigned char *p = buf + 24 * i;
        regions[i].nr = readBigEndian32(p);
        regions[i].ra1 = readBigEndian32(p + 8) / GSC_SCALE;
        regions[i].ra2 = readBigEndian32(p + 12) / GSC_SCALE;
        regions[i].dec1 = readBigEndian32(p + 16) / GSC_SCALE - 90.0;
        regions[i].dec2 = readBigEndian32(p + 20) / GSC_SCALE - 90.0;
        if (regions[i].nr < 1 || regions[i].ra1 > regions[i].ra2 || regions[i].dec1 > regions[i].dec2)
            bye("Error: unexpected record in GSC regions.bin\n");
    }
    free(buf);
}

/*
 * regionFile - path of the file of a region (as in gsc/src/find_reg.c)
 */
static void regionFile(char *path, size_t size, int nreg) {
    static const int range[24] = {1,594,1178,1729,2259,2781,3246,3652,4014,4294,4492,
        4615,4663,5260,5838,6412,6989,7523,8022,8464,8840,9134,9346,9490};
    static const char *subdir[24] = {"N0000","N0730","N1500","N2230","N3000","N3730",
        "N4500","N5230","N6000","N6730","N7500","N8230","S0000",
        "S0730","S1500","S2230","S3000","S3730","S4500","S5230",
        "S6000","S6730","S7500","S8230"};
    int i;
    for (i = 23; i >= 0; i--)
        if (nreg >= range[i]) break;
    if (i < 0) bye("Error: invalid GSC region number\n");
    char rel[32];
    snprintf(rel, sizeof(rel), "/%s/%04d.GSC", subdir[i], nreg);
    gscPath(path, size, rel);
}

/*
 * loadRegion - decodes a region file (as in gsc/src/get_head.c and decode_c.c)
 * The file starts with an ASCII header whose first field is its length in bytes:
 *   len vers region nobj amin amax dmin dmax magoff scale_ra scale_dec ...
 * followed by 12-byte packed records with id (14 bits), RA (22) and Decl (19).
 */
static void loadRegion(GSCregion *reg) {
    char path[512];
    regionFile(path, sizeof(path), reg->nr);
    FILE *f = fopen(path, "rb");
    if (f == nullptr) {
        perror(path);
        exit(1);
    }
    fseek(f, 0L, SEEK_END);
    long size = ftell(f);
    fseek(f, 0L, SEEK_SET);
    unsigned char *buf = (unsigned char *) malloc(size + 1);
    if (buf == nullptr || fread(buf, 1, size, f) != (size_t) size) bye("Error: cannot read GSC region file\n");
    fclose(f);
    buf[size] = '\0';

    int lheader, vers, region, nobj;
    double amin, amax, dmin, dmax, magoff, scale_ra, scale_dec;
    if (sscanf((char *) buf, "%d %d %d %d %lf %lf %lf %lf %lf %lf %lf",
            &lheader, &vers, &region, &nobj, &amin, &amax, &dmin, &dmax,
            &magoff, &scale_ra, &scale_dec) != 11 || region != reg->nr || lheader > size) {
        fprintf(stderr, "Error: bad header in %s\n", path);
        exit(1);
    }

    int n = (size - lheader) / GSC_RECLEN;
    reg->id = (int *) malloc(n * sizeof(int));
    reg->x = (double *) malloc(n * sizeof(double));
    reg->y = (double *) malloc(n * sizeof(double));
    reg->z = (double *) malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) {
        const unsigned char *c = buf + lheader + GSC_RECLEN * i;
        int id = ((c[0] & 127) << 7) | (c[1] >> 1);
        int da = (int) ((((unsigned int) (c[1] & 1) << 24) | ((unsigned int) c[2] << 16) |
                         ((unsigned int) c[3] << 8) | c[4]) >> 3);
        int dd = ((c[4] & 7) << 16) | (c[5] << 8) | c[6];
        double ra = da / scale_ra + amin;
        if (ra < 0.0) ra += 360.0;
        if (ra >= 360.0) ra -= 360.0;
        double decl = dd / scale_dec + dmin;
        reg->id[i] = id;
        sph2rec(ra, decl, &reg->x[i], &reg->y[i], &reg->z[i]);
    }
    free(buf);
    reg->nstars = n;
    reg->loaded = true;
}

/*
 * raOverlap - true if [a1, a2] intersects [b1, b2] modulo 360 degrees
 */
static bool raOverlap(double a1, double a2, double b1, double b2) {
    for (int k = -1; k <= 1; k++) {
        double s = 360.0 * k;
        if (a1 <= b2 + s && b1 + s <= a2) return true;
    }
    return false;
}

#endif /* WITH_GSC && GSC_DIRECT */

/*
 * findGSCStar - Search for the nearest star in the Guide Star Catalogue
 *
 * Parameters:
 *   RA              - Right ascension in decimal degrees
 *   Decl            - Declination in decimal degrees
 *   epoch           - Epoch of coordinates in Besselian years
 *   minDistanceOutput - Search threshold in arcseconds
 *
 * Returns:
 *   true if a GSC star is found within threshold, false otherwise
 *   (always false when compiled without WITH_GSC)
 *   (getGSCId() and getDist() give the identifier and distance of that star)
 *
 * Notes:
 *   - Coordinates are automatically precessed to J2000.0 before GSC search
 *   - GSC_DIRECT returns the nearest GSC entry; GSC_TOOL returns the first
 *     one printed by the tool (file order, not necessarily the nearest)
 *   - GSC_TOOL calls: gsc/bin/gsc -c RA Decl -r radius -p 2
 */
bool findGSCStar(double RA, double Decl, double epoch, double minDistanceOutput) {
#ifndef WITH_GSC
    (void) RA; (void) Decl; (void) epoch; (void) minDistanceOutput;
    return false;
#else
    // Convert coordinates from Besselian epoch to J2000.0
    double RAtarget = RA;
    double Decltarget = Decl;
    transform(epoch, 2000.0, &RAtarget, &Decltarget);

    // Ensure coordinates are in valid ranges
    if (RAtarget < 0.0) RAtarget += 360.0;
    if (RAtarget >= 360.0) RAtarget -= 360.0;

    double tx, ty, tz;
    sph2rec(RAtarget, Decltarget, &tx, &ty, &tz);

#ifdef GSC_DIRECT
    if (regions == nullptr) loadRegionIndex();

    // Search box: Decl +/- r and RA +/- r/cos(Decl), with some margin
    double r = minDistanceOutput / 3600.0;
    double margin = r + 0.001;
    double d1 = Decltarget - margin;
    double d2 = Decltarget + margin;
    double a1, a2;
    double cosd = cos(Decltarget * PI / 180.0);
    if (d1 <= -90.0 || d2 >= 90.0 || margin >= 90.0 * cosd) {
        a1 = 0.0;
        a2 = 360.0;
    } else {
        double halfWidth = asin(sin(margin * PI / 180.0) / cosd) * 180.0 / PI;
        a1 = RAtarget - halfWidth;
        a2 = RAtarget + halfWidth;
    }

    double maxCos = arcsecToCosDistance(minDistanceOutput);
    GSCregion *bestReg = nullptr;
    int bestIndex = -1;
    for (int i = 0; i < nregions; i++) {
        GSCregion *reg = &regions[i];
        if (reg->dec2 < d1 || reg->dec1 > d2) continue;
        if (!raOverlap(a1, a2, reg->ra1, reg->ra2)) continue;
        if (!reg->loaded) loadRegion(reg);
        for (int j = 0; j < reg->nstars; j++) {
            double c = calcCosDistance(reg->x[j], reg->y[j], reg->z[j], tx, ty, tz);
            if (c > maxCos) {
                maxCos = c;
                bestReg = reg;
                bestIndex = j;
            }
        }
    }
    if (bestReg == nullptr) return false;
    snprintf(gscId, sizeof(gscId), "%05d%05d", bestReg->nr, bestReg->id[bestIndex]);
    dist = 3600.0 * calcAngularDistance(bestReg->x[bestIndex], bestReg->y[bestIndex], bestReg->z[bestIndex], tx, ty, tz);
    return true;
#endif /* GSC_DIRECT */

#ifdef GSC_TOOL
    char command[1024];
    char result_line[256];
    char gscDir[512];
    FILE *pipe;

    // Convert threshold from arcseconds to arcminutes
    double radiusArcmin = minDistanceOutput / 60.0;

    // Build GSC command with proper environment variable and path
    gscPath(gscDir, sizeof(gscDir), "");
    snprintf(command, sizeof(command),
                "GSCDAT=%s %s/bin/gsc -c \"%.8f %+.8f\" -r %.2f -p 2 2>/dev/null",
                gscDir, gscDir, RAtarget, Decltarget, radiusArcmin);

    // Execute GSC tool
    pipe = popen(command, "r");
    if (pipe == nullptr) {
        printf("Warning: Could not execute GSC tool\n");
        return false;
    }

    // Check if we got any results
    bool found = false;

    while (fgets(result_line, sizeof(result_line), pipe) != nullptr) {
        // Skip empty lines and comments
        if (strlen(result_line) < 10 || result_line[0] == '#' || result_line[0] == '!') {
            continue;
        }

        // Check if this looks like a GSC star result (starts with digits)
        if (isdigit(result_line[0])) {
            found = true;

            // Extract GSC ID (first field)
            float gscRA, gscDecl;
            sscanf(result_line, "%15s %f %f", gscId, &gscRA, &gscDecl);
            double gx, gy, gz;
            sph2rec((double) gscRA, (double)gscDecl, &gx, &gy, &gz);
            dist = 3600.0 * calcAngularDistance(gx, gy, gz, tx, ty, tz);
        }

        if (found) { break; }
    }
    pclose(pipe);
    return found;
#endif /* GSC_TOOL */
#endif /* WITH_GSC */
}
