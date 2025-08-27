#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "msd.h"
#include "LAMMPSParser.h"
#include "analysis.h"
#include "configParser.h"
#include "rarray.h"

//#define SKIP 125 // Questo è lo spacing usato nel paper, 5000bp/(40 bp/bead) \simeq 125 beads

struct dMSDconfig {
    int64_t T_EQ;           // Equilibration time
    int64_t BEADS_SKIP;

    int64_t* mol_ids605;       // List of molecule IDs
    int64_t  mol_ids605_size;

    int64_t* mol_ids606;       // List of molecule IDs
    int64_t  mol_ids606_size;

    int64_t* mol_ids607;       // List of molecule IDs
    int64_t  mol_ids607_size;

    char* input_file;
    char* d2_output_file;
    char* VAR_output_file;
    char* d2_VAR_output_file;
    char* d_folder_str;
    char* single_dMSD_folder_str;
};

void free_dMSDconfig(struct dMSDconfig* cfg) {
    free(cfg->mol_ids605);
    free(cfg->mol_ids606);
    free(cfg->mol_ids607);

    free(cfg->input_file);
    free(cfg->d2_output_file);
    free(cfg->VAR_output_file);
    free(cfg->d2_VAR_output_file);

    free(cfg->d_folder_str);
    free(cfg->single_dMSD_folder_str);
}


int read_dMSDconfig(const char* filename, struct dMSDconfig* cfg) {
    FILE* f = fopen(filename, "r");
    if (!f) {
        perror("Failed to open TOML file");
        return -1;
    }

    // Create a TOML parser
    char errbuf[200];
    toml_table_t *toml_table = toml_parse_file(f, errbuf, sizeof(errbuf));
    fclose(f);

    if (!toml_table) {
        fprintf(stderr, "Failed to parse TOML file: %s\n", filename);
        return -1;
    }

    // READ `T_EQ` (int64_t, required)
    toml_datum_t t_eq = toml_int_in(toml_table, "T_EQ");
    if (!t_eq.ok) {
        fprintf(stderr, "Missing required field: T_EQ\n");
        toml_free(toml_table);
        return -3;
    }
    cfg->T_EQ = t_eq.u.i;

    // READ `SKIP` (int64_t, required)
    toml_datum_t skip = toml_int_in(toml_table, "BEADS_SKIP");
    if (!skip.ok) {
        fprintf(stderr, "Missing required field: BEADS_SKIP\n");
        toml_free(toml_table);
        return -3;
    }
    cfg->BEADS_SKIP = skip.u.i;


    read_int64_array_from_field(toml_table, "mol_ids605",    &cfg->mol_ids605,    &cfg->mol_ids605_size);
    read_int64_array_from_field(toml_table, "mol_ids606",    &cfg->mol_ids606,    &cfg->mol_ids606_size);
    read_int64_array_from_field(toml_table, "mol_ids607",    &cfg->mol_ids607,    &cfg->mol_ids607_size);

    // Read filenames from config file.
    // If the field doesn't exist, it will return NULL
    cfg->input_file             = read_filename_from_field(toml_table, "input_file");
    cfg->d2_output_file         = read_filename_from_field(toml_table, "d2_input_file");
    cfg->VAR_output_file        = read_filename_from_field(toml_table, "VAR_output_file");
    cfg->d2_VAR_output_file     = read_filename_from_field(toml_table, "d2_VAR_output_file");
    cfg->d_folder_str           = read_filename_from_field(toml_table, "d_folder_str");
    cfg->single_dMSD_folder_str = read_filename_from_field(toml_table, "single_dMSD_folder_str");

    toml_free(toml_table);
    return 0;
}


int main(const int argc, char* argv[]) {
    // Let's read filename and output_file from the command line
    if (argc != 2) {
        printf("Usage: %s <dMSDconfig.toml>\n", argv[0]);
        printf("Input provided:\n");
        for(int a=0; a<argc; a++) {
            printf("\t%s\n", argv[a]);
        }
        return 1;
    }
    const char* configfile = argv[1];

    // READ CONFIGURATION FILE
    struct dMSDconfig cfg;
    read_dMSDconfig(configfile, &cfg);


    printf("Config Loaded:\n");
    printf("\tT_EQ=%ld\n", cfg.T_EQ);
    printf("\tinput_file=%s\n", cfg.input_file);
    printf("\td2_output_file=%s\n", cfg.d2_output_file);
    printf("\tVAR_output_file=%s\n", cfg.VAR_output_file);
    printf("\td2_VAR_output_file=%s\n", cfg.d2_VAR_output_file);
    printf("\n");


    // READ LAMMPS DATA
    LAMMPSData data;

    printf("Reading LAMMPS data from %s\n", cfg.input_file);
    {
        printf("Setting T_EQ = %ld\n", cfg.T_EQ);
        initLAMMPSData(cfg.input_file, &data, cfg.T_EQ);
        checkTimestepMismatch(&data);

        printf("\tNumber of atoms: %ld\n", data.num_atoms);
        printf("\tNumber of timesteps: %ld\n", data.num_timesteps);
        printf("\tDelta timestep: %ld\n", data.deltaTimestep);
        printf("\tFirst timestep: %ld\n", data.timesteps[0]);
        printf("\tLast timestep: %ld\n", data.timesteps[data.num_timesteps-1]);
        printf("\tFirst atom: %ld\n", data.atomIds[0]);
        printf("\tFirst molecule: %ld\n", data.moleculeIds[0]);
        printf("\tFirst atom type: %ld\n", data.atomTypes[0]);

        printf("BOX:\n");
        printf("\t%.16e %.16e\n", data.box[0], data.box[1]);
        printf("\t%.16e %.16e\n", data.box[2], data.box[3]);
        printf("\t%.16e %.16e\n", data.box[4], data.box[5]);

        printf("COORDINATES:\n");
        readLAMMPSCoordinates(cfg.input_file, &data, cfg.T_EQ);
        printf("\tFirst coordinate: %f %f %f\n", data.frames[0]->coordinates[0], data.frames[0]->coordinates[1], data.frames[0]->coordinates[2]);

        int64_t lastFrame = (data.num_timesteps-1);
        int64_t lastParticle = (data.num_atoms-1)*3;
        printf("\tLast coordinate:  %f %f %f\n", data.frames[lastFrame]->coordinates[lastParticle  ],
                                                     data.frames[lastFrame]->coordinates[lastParticle+1],
                                                     data.frames[lastFrame]->coordinates[lastParticle+2]);
    }



    /* -------------------------------------------------------------- */
    // Setup relevant variables for accumulation and open files from writing
    int64_t total_n_windows = (data.timesteps[data.num_timesteps-1] - data.timesteps[0] + data.deltaTimestep - 1 ) / data.deltaTimestep;
    total_n_windows+=1; // Zero length window. I expect it to be zero and compute that as a check

    double* ave_dMSD_d2  = (double*) calloc(total_n_windows, sizeof(double));
    double* ave_dMSD_VAR = (double*) calloc(total_n_windows, sizeof(double));

    int64_t n_couples = 0;     // Count the number of couples for normalisation

    /* Open file for saving distance squared and variance for each couple */
    FILE* d2_VAR_output_file = fopen(cfg.d2_VAR_output_file, "w");
    fprintf(d2_VAR_output_file, "# molId1, molId2, <d>^2, <d^2>-<d>^2\n");

    double* diff_v = (double*) malloc(3*data.num_timesteps*sizeof(double));


    // Iterate over all the molId contained in cfg.mol_ids605 (len: cfg.mol_ids605_size )
    printf("Computing dMSD for 605-606 with SKIP=%ld\n", cfg.BEADS_SKIP);
    for(int m605=0; m605<cfg.mol_ids605_size; m605++) {
        int64_t  molId605 = cfg.mol_ids605[m605];

        int64_t numOfSelectedAtoms605;
        int64_t* mol605_atIds = getAtomsFromMoleculeList(&data, &molId605, 1, &numOfSelectedAtoms605 );

        double* bead_coord605 = getBeadTrajectory(&data, mol605_atIds[0]); // USe only one bead per ring. Take the first in the list

        // Iterate on all the beads related to maxi 606
        for(int m606=0; m606<cfg.mol_ids606_size; m606++) {
            int64_t  molId606 = cfg.mol_ids606[m606];

            int64_t numOfSelectedAtoms606;
            int64_t* mol606_atIds = getAtomsFromMoleculeList(&data, &molId606, 1, &numOfSelectedAtoms606 );

            // If the minicircle is intersected by two maxirings, do not compute the dMSD of the minicircle's bead with itself
            if (mol605_atIds[0] == mol606_atIds[0])
                continue;

            double* bead_coord606 = getBeadTrajectory(&data, mol606_atIds[0]); // USe only one bead per ring. Take the first in the list



            char path[1024]; // Open file for writing distance between couples
            snprintf(path, sizeof(path), "%s/%ld_%ld_d.csv", cfg.d_folder_str, mol605_atIds[0], mol606_atIds[0]);
            FILE* d_output_file = fopen(path, "w");
            fprintf(d_output_file, "# Distance between particles %ld and %ld\n", mol605_atIds[0], mol606_atIds[0]);
            fprintf(d_output_file, "# t, d\n");


            // Compute the difference vector and the average distance squared
            double ave_y[3] = {0, 0, 0}; // Average vector of all couples
            double ave_d  = 0;
            double ave_d2 = 0;
            for(int64_t t=0; t<data.num_timesteps; t++) {
                diff_v[3*t  ] = bead_coord605[3*t  ]-bead_coord606[3*t];
                diff_v[3*t+1] = bead_coord605[3*t+1]-bead_coord606[3*t+1];
                diff_v[3*t+2] = bead_coord605[3*t+2]-bead_coord606[3*t+2];

                // Accumulate average vector
                ave_y[0] += diff_v[3*t  ] / data.num_timesteps;
                ave_y[1] += diff_v[3*t+1] / data.num_timesteps;
                ave_y[2] += diff_v[3*t+2] / data.num_timesteps;

                // Accumulate average distance
                double d = sqrt(diff_v[3*t]*diff_v[3*t] + diff_v[3*t+1]*diff_v[3*t+1] + diff_v[3*t+2]*diff_v[3*t+2]);
                ave_d  +=   d / data.num_timesteps;
                ave_d2 += d*d / data.num_timesteps;

                fprintf(d_output_file, "%ld, %lf\n", data.timesteps[t], d);
            }
            free(bead_coord606);
            fclose(d_output_file);

            double* bead_dMSD = compute_time_averaged_msd(diff_v, data.timesteps, data.num_timesteps, data.deltaTimestep);

            // Open file for writing dMSD of the couple between couples
            char path_dMSD[1024];
            snprintf(path_dMSD, sizeof(path_dMSD), "%s/%ld_%ld_d.csv", cfg.single_dMSD_folder_str, mol605_atIds[0], mol606_atIds[0]);
            FILE* dMSD_output_file = fopen(path_dMSD, "w");
            fprintf(dMSD_output_file, "# dMSD between particles %ld and %ld\n", mol605_atIds[0], mol606_atIds[0]);
            fprintf(dMSD_output_file, "# t, dMSD\n");

            // Accumulate the MSD into the average vector
            double ave_y2 = ave_y[0]*ave_y[0] + ave_y[1]*ave_y[1] + ave_y[2]*ave_y[2];
            for(int64_t t=0; t<total_n_windows; t++) {
                ave_dMSD_d2[t]  += bead_dMSD[t] / (ave_d*ave_d);
                ave_dMSD_VAR[t] += bead_dMSD[t] / ( 2*(ave_d2-ave_y2) );

                fprintf(dMSD_output_file, "%10ld %12.6f\n", t*data.deltaTimestep, bead_dMSD[t]);
            }
            fprintf(d2_VAR_output_file, "%ld, %ld, %lf, %lf\n", mol605_atIds[0], mol606_atIds[0], ave_d*ave_d, ave_d2 - ave_d*ave_d);
            free(bead_dMSD);
            n_couples++;

            fclose(dMSD_output_file);
            free(mol606_atIds);
        }


        // And also 607
        printf("Computing dMSD for 605-607 with SKIP=%ld\n", cfg.BEADS_SKIP);
        for(int m607=0; m607<cfg.mol_ids607_size; m607++) {
            int64_t  molId607 = cfg.mol_ids607[m607];

            int64_t numOfSelectedAtoms607;
            int64_t* mol607_atIds = getAtomsFromMoleculeList(&data, &molId607, 1, &numOfSelectedAtoms607 );

            // If the minicircle is intersected by two maxirings, do not compute the dMSD of the minicircle's bead with itself
            if (mol605_atIds[0] == mol607_atIds[0])
                continue;

            double* bead_coord607 = getBeadTrajectory(&data, mol607_atIds[0]); // USe only one bead per ring. Take the first in the list


            char path[1024]; // Open file for writing distance between couples
            snprintf(path, sizeof(path), "%s/%ld_%ld_d.csv", cfg.d_folder_str, mol605_atIds[0], mol607_atIds[0]);
            FILE* d_output_file = fopen(path, "w");
            fprintf(d_output_file, "# Distance between particles %ld and %ld\n", mol605_atIds[0], mol607_atIds[0]);
            fprintf(d_output_file, "# t, d\n");


            // Compute the difference vector and the average distance squared
            double ave_y[3] = {0, 0, 0}; // Average vector of all couples
            double ave_d  = 0;
            double ave_d2 = 0;
            for(int64_t t=0; t<data.num_timesteps; t++) {
                diff_v[3*t  ] = bead_coord605[3*t  ]-bead_coord607[3*t];
                diff_v[3*t+1] = bead_coord605[3*t+1]-bead_coord607[3*t+1];
                diff_v[3*t+2] = bead_coord605[3*t+2]-bead_coord607[3*t+2];

                // Accumulate average vector
                ave_y[0] += diff_v[3*t  ] / data.num_timesteps;
                ave_y[1] += diff_v[3*t+1] / data.num_timesteps;
                ave_y[2] += diff_v[3*t+2] / data.num_timesteps;

                // Accumulate average distance
                double d = sqrt(diff_v[3*t]*diff_v[3*t] + diff_v[3*t+1]*diff_v[3*t+1] + diff_v[3*t+2]*diff_v[3*t+2]);
                ave_d  +=   d / data.num_timesteps;
                ave_d2 += d*d / data.num_timesteps;

                fprintf(d_output_file, "%ld, %lf\n", data.timesteps[t], d);
            }
            free(bead_coord607);
            fclose(d_output_file);

            double* bead_dMSD = compute_time_averaged_msd(diff_v, data.timesteps, data.num_timesteps, data.deltaTimestep);

            // Open file for writing dMSD of the couple between couples
            char path_dMSD[1024];
            snprintf(path_dMSD, sizeof(path_dMSD), "%s/%ld_%ld_d.csv", cfg.single_dMSD_folder_str, mol605_atIds[0], mol607_atIds[0]);
            FILE* dMSD_output_file = fopen(path_dMSD, "w");
            fprintf(dMSD_output_file, "# dMSD between particles %ld and %ld\n", mol605_atIds[0], mol607_atIds[0]);
            fprintf(dMSD_output_file, "# t, dMSD\n");

            // Accumulate the MSD into the average vector
            double ave_y2 = ave_y[0]*ave_y[0] + ave_y[1]*ave_y[1] + ave_y[2]*ave_y[2];
            for(int64_t t=0; t<total_n_windows; t++) {
                ave_dMSD_d2[t]  += bead_dMSD[t] / (ave_d*ave_d);
                ave_dMSD_VAR[t] += bead_dMSD[t] / ( 2*(ave_d2-ave_y2) );
                fprintf(dMSD_output_file, "%10ld %12.6f\n", t*data.deltaTimestep, bead_dMSD[t]);
            }
            fprintf(d2_VAR_output_file, "%ld, %ld, %lf, %lf\n", mol605_atIds[0], mol607_atIds[0], ave_d*ave_d, ave_d2 - ave_d*ave_d);

            free(bead_dMSD);
            n_couples++;

            fclose(dMSD_output_file);
            free(mol607_atIds);
        }


        free(bead_coord605);
        free(mol605_atIds);
    }
    /* -------------------------------------------------------------- */


    printf("Computing dMSD for 606-607 with SKIP=%ld\n", cfg.BEADS_SKIP);
    for(int m606=0; m606<cfg.mol_ids606_size; m606++) {
        int64_t  molId606 = cfg.mol_ids606[m606];

        int64_t numOfSelectedAtoms606;
        int64_t* mol606_atIds = getAtomsFromMoleculeList(&data, &molId606, 1, &numOfSelectedAtoms606 );
        double* bead_coord606 = getBeadTrajectory(&data, mol606_atIds[0]); // USe only one bead per ring. Take the first in the list


        // And also 607
        for(int m607=0; m607<cfg.mol_ids607_size; m607++) {
            int64_t  molId607 = cfg.mol_ids607[m607];

            int64_t numOfSelectedAtoms607;
            int64_t* mol607_atIds = getAtomsFromMoleculeList(&data, &molId607, 1, &numOfSelectedAtoms607 );

            // If the minicircle is intersected by two maxirings, do not compute the dMSD of the minicircle's bead with itself
            if (mol606_atIds[0] == mol607_atIds[0])
                continue;

            double* bead_coord607 = getBeadTrajectory(&data, mol607_atIds[0]); // USe only one bead per ring. Take the first in the list


            char path[1024]; // Open file for writing distance between couples
            snprintf(path, sizeof(path), "%s/%ld_%ld_d.csv", cfg.d_folder_str, mol606_atIds[0], mol607_atIds[0]);
            FILE* d_output_file = fopen(path, "w");
            fprintf(d_output_file, "# Distance between particles %ld and %ld\n", mol606_atIds[0], mol607_atIds[0]);
            fprintf(d_output_file, "# t, d\n");


            // Compute the difference vector and the average distance squared
            double ave_y[3] = {0, 0, 0}; // Average vector of all couples
            double ave_d  = 0;
            double ave_d2 = 0;
            for(int64_t t=0; t<data.num_timesteps; t++) {
                diff_v[3*t  ] = bead_coord606[3*t  ]-bead_coord607[3*t];
                diff_v[3*t+1] = bead_coord606[3*t+1]-bead_coord607[3*t+1];
                diff_v[3*t+2] = bead_coord606[3*t+2]-bead_coord607[3*t+2];

                // Accumulate average vector
                ave_y[0] += diff_v[3*t  ] / data.num_timesteps;
                ave_y[1] += diff_v[3*t+1] / data.num_timesteps;
                ave_y[2] += diff_v[3*t+2] / data.num_timesteps;

                // Accumulate average distance
                double d = sqrt(diff_v[3*t]*diff_v[3*t] + diff_v[3*t+1]*diff_v[3*t+1] + diff_v[3*t+2]*diff_v[3*t+2]);
                ave_d  +=   d / data.num_timesteps;
                ave_d2 += d*d / data.num_timesteps;

                fprintf(d_output_file, "%ld, %lf\n", data.timesteps[t], d);
            }
            free(bead_coord607);
            fclose(d_output_file);

            double* bead_dMSD = compute_time_averaged_msd(diff_v, data.timesteps, data.num_timesteps, data.deltaTimestep);

            // Open file for writing dMSD of the couple between couples
            char path_dMSD[1024];
            snprintf(path_dMSD, sizeof(path_dMSD), "%s/%ld_%ld_d.csv", cfg.single_dMSD_folder_str, mol606_atIds[0], mol607_atIds[0]);
            FILE* dMSD_output_file = fopen(path_dMSD, "w");
            fprintf(dMSD_output_file, "# dMSD between particles %ld and %ld\n", mol606_atIds[0], mol607_atIds[0]);
            fprintf(dMSD_output_file, "# t, dMSD\n");

            // Accumulate the MSD into the average vector
            double ave_y2 = ave_y[0]*ave_y[0] + ave_y[1]*ave_y[1] + ave_y[2]*ave_y[2];
            for(int64_t t=0; t<total_n_windows; t++) {
                ave_dMSD_d2[t]  += bead_dMSD[t] / (ave_d*ave_d);
                ave_dMSD_VAR[t] += bead_dMSD[t] / ( 2*(ave_d2-ave_y2) );
                fprintf(dMSD_output_file, "%10ld %12.6f\n", t*data.deltaTimestep, bead_dMSD[t]);
            }
            fprintf(d2_VAR_output_file, "%ld, %ld, %lf, %lf\n", mol606_atIds[0], mol607_atIds[0], ave_d*ave_d, ave_d2 - ave_d*ave_d);

            free(bead_dMSD);
            n_couples++;

            fclose(dMSD_output_file);
            free(mol607_atIds);
        }


        free(bead_coord606);
        free(mol606_atIds);
    }



    // Normalize by the number of couples
    for(int64_t t=0; t<total_n_windows; t++) {
        ave_dMSD_d2[t]  = ave_dMSD_d2[t]  / ( (double) n_couples);
        ave_dMSD_VAR[t] = ave_dMSD_VAR[t] / ( (double) n_couples);
    }



    fclose(d2_VAR_output_file);

    // Let's now print the output to file
    FILE* output_file = fopen(cfg.d2_output_file, "w");
    printf("\t saving to %s\n", cfg.d2_output_file);
    fprintf(output_file, "# TIMESTEP <dMSD/(<d>^2)> \n");
    for (int64_t t=0; t<total_n_windows; t++) {
        fprintf(output_file, "%10ld %12.6f\n", t*data.deltaTimestep, ave_dMSD_d2[t]);
    }
    fclose(output_file);
    free(ave_dMSD_d2);


    // Let's now print the output to file
    output_file = fopen(cfg.VAR_output_file, "w");
    printf("\t saving to %s\n", cfg.VAR_output_file);
    fprintf(output_file, "# TIMESTEP <dMSD/(<d^2>-<d>^2)> \n");
    for (int64_t t=0; t<total_n_windows; t++) {
        fprintf(output_file, "%10ld %12.6f\n", t*data.deltaTimestep, ave_dMSD_VAR[t]);
    }
    fclose(output_file);
    free(ave_dMSD_VAR);



    freeLAMMPSData(&data);
    free_dMSDconfig(&cfg);

    free(diff_v);

    return 0;
}
