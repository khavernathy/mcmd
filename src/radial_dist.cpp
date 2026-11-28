#include <iostream>
#include <string>
#ifdef WINDOWS
#include <string.h>
#else
#include <strings.h>
#endif
#include <algorithm>
#include <stdio.h>
#define _USE_MATH_DEFINES
#include <math.h>
#include <map>
#include <string>
#include <stdlib.h>
#include <ostream>
#include <sstream>
#include <fstream>

/* quick function for getting volume of a sphere (for normalization of distribution) */
double sphere_volume(double r) {
    return (4.0 / 3.0) * M_PI * (r * r * r);
}

/* THIS FUNCTION SETS UP THE INITIAL VECTOR FOR RADIAL DISTRIBUTION */
void setupRadialDist(System& system) {
    int num_bins = ceil(system.stats.radial_max_dist / system.stats.radial_bin_size);
    printf("The number of radial bins to create is %i\n", num_bins);
    printf("The number of different g(r) pair calculations is %i\n", (int)system.stats.radial_centroid.size());

    vector<long unsigned int> dummy;  // dummy to push into the vector of g(r)'s

    // make vectors to hold each g(r), and fill each with zero in all bins
    for (int z = 0; z < system.stats.radial_centroid.size(); z++) {
        for (int i = 0; i < num_bins; i++) {
            dummy.push_back(0);  // fill each g(r) bin with zero
        }
        system.stats.radial_bins.push_back(dummy);
        dummy.clear();
    }
    // so if max = 10 and size = 0.2, 50 bins are created with index 0->49.
    // if dist between 0.0 and 0.2, index 0++, etc.
    // ... if dist between 9.8 and 10.0, index 49++.

    return;
}


/* THIS FUNCTION WILL BE CALLED EVERY CORRTIME AND WILL ADD TO BINS AS NEEDED */
void radialDist(System& system) {
    const double bin_size = system.stats.radial_bin_size;
    const double max_dist = system.stats.radial_max_dist;

    struct Site {
        int mol, atom;
        bool is_centroid, is_counterpart;
    };
    std::vector<Site> sites;

    for (int y = 0; y < (int)system.stats.radial_bins.size(); y++) {
        const string& centroid = system.stats.radial_centroid[y];
        const string& counterpart = system.stats.radial_counterpart[y];

        // Collect the atoms that take part in this g(r) once, instead of
        // comparing two strings for every one of the N^2 atom pairs.
        sites.clear();
        for (int i = 0; i < (int)system.molecules.size(); i++) {
            for (int j = 0; j < (int)system.molecules[i].atoms.size(); j++) {
                const string& name = system.molecules[i].atoms[j].name;
                const bool cen = (name == centroid), cp = (name == counterpart);
                if (cen || cp) sites.push_back({i, j, cen, cp});
            }
        }

        // all ordered pairs (a, b) of a centroid with a counterpart, either way
        // round, including intramolecular pairs (MD sometimes needs them)
        for (const Site& a : sites) {
            for (const Site& b : sites) {
                if (a.mol == b.mol && a.atom == b.atom) continue;  // no self interaction (r=0)
                if (!((a.is_centroid && b.is_counterpart) || (a.is_counterpart && b.is_centroid))) continue;
                if (system.stats.radial_exclude_molecules && a.mol == b.mol)
                    continue;  // exclude self-molecule interactions
                double* distances = getDistanceXYZ(system, a.mol, a.atom, b.mol, b.atom);
                double r = distances[3];
                if (r < max_dist) {
                    // determine index of radial_bins
                    int indexr = floor(r / bin_size);  // so 0.02/0.2 -> index 0; 0.25/0.2 -> index 1..
                    system.stats.radial_bins[y][indexr]++;
                }  // end dist<max_dist
            }
        }
    }  // end bins loop for different g(r)'s
    return;
}

/* THIS FUNCTION WILL BE CALLED AFTER EACH CORRTIME AND WRITE THE RADIAL DISTRIBUTION DATA TO FILE */
void writeRadialDist(System& system) {
    for (int y = 0; y < (int)system.stats.radial_bins.size(); y++) {
        string suffix = to_string(y);
        string radfilename = system.stats.radial_file;
        radfilename = radfilename + suffix;
        remove(radfilename.c_str());  // JIC

        ofstream radfile;
        radfile.open(radfilename, ios_base::app);
        radfile << "#r_(" << system.stats.radial_centroid[y].c_str() << "--"
                << system.stats.radial_counterpart[y].c_str() << ")   #count(normalized%)\n";
        radfile << "0       0\n";

        double spherev = 0.0;
        double prevspherev = 0.0;
        double sum = 0.0;

        //loop to generate sum

        for (int i = 0; i < system.stats.radial_bins[y].size(); i++) {
            spherev = sphere_volume((i + 1) * system.stats.radial_bin_size);
            sum += system.stats.radial_bins[y][i] / (spherev - prevspherev);
            prevspherev = spherev;
        }

        // reset previous sphere volume
        prevspherev = 0.0;

        // loop to write normalized counts
        for (int i = 0; i < system.stats.radial_bins[y].size(); i++) {
            spherev = sphere_volume((i + 1) * system.stats.radial_bin_size);
            radfile << (((double)(i + 1) * system.stats.radial_bin_size) -
                        (system.stats.radial_bin_size / 2.0));  // offset to middle of bin-range
            radfile << "        ";
            // normalize as density of sorbates in selected r-region (N/V)
            // with respect to sum. i.e. the integral of g(r) from 0 -> maximum r = 1
            radfile << system.stats.radial_bins[y][i] / (spherev - prevspherev) / sum;  //*100;
            radfile << "\n";
            prevspherev = spherev;
        }
        radfile.close();

    }  // end loop y for different g(r)'s
    return;
}


// this is a special-case g(r) where atoms within a radius from (0,0,0) are counted.
void countAtomInRadius(System& system, string atomname, double radius) {
    int count = 0;
    double r = 0;
    // loop through all atoms and count the number that are within radius
    for (int i = 0; i < system.molecules.size(); i++) {
        for (int j = 0; j < system.molecules[i].atoms.size(); j++) {
            if (system.molecules[i].atoms[j].name == atomname) {
                for (int n = 0; n < 3; n++)
                    r += system.molecules[i].atoms[j].pos[n] * system.molecules[i].atoms[j].pos[n];

                r = sqrt(r);
                if (r <= radius) count++;
            }
        }
    }

    system.stats.dist_within.value = count;
}
