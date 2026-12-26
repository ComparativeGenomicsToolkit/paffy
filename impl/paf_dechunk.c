/*
 * paffy dechunk: Used with fasta_chunk, switches the coordinates of the pafs
 * to use the original sequences passed into fasta_chunk.
 *
 * Released under the MIT license, see LICENSE.txt
 */

#include "paf.h"
#include <getopt.h>
#include <time.h>
#include "bioioC.h"
#include "sonLib.h"

 static void usage(void) {
     fprintf(stderr, "paffy dechunk [options], version 0.1\n");
     fprintf(stderr, "Used in conjunction with fasta_chunk.\n"
                     "Modifies paf coordinates to remove the chunk coordinate name encoding created by fasta_chunk.\n");
     fprintf(stderr, "-i --inputFile : Input paf file to dechunk. If not specified reads from stdin\n");
     fprintf(stderr, "-o --outputFile : Output paf file. If not specified outputs to stdout\n");
     fprintf(stderr, "-l --logLevel : Set the log level\n");
     fprintf(stderr, "-h --help : Print this help message\n");
 }

// Read a number as decode_fasta_header's sscanf("%" PRIi64) does, which is strtoll in base 0
static int64_t parse_chunk_number(char *s, char *contig) {
    char *end;
    int64_t i = strtoll(s, &end, 0);
    if(end == s) {
        st_errAbort("Paf sequence name is not of the form <name>|<length>|<start> made by faffy chunk: %s", contig);
    }
    return i;
}

/*
 * As decode_fasta_header, for a name of the form <name>|<length>|<start> that faffy chunk makes. That splits the name
 * at every '|', copying each field, reads the numbers with sscanf and joins the rest back together, which was 15% of
 * paffy dechunk's time on hspZ pafs. Cutting the name at the second last '|' in place gives the same name.
 */
static void convertCoordinatesP(char **contig, int64_t *start, int64_t *end, int64_t *length) {
    char *name = *contig;
    char *start_bar = strrchr(name, '|'), *length_bar = NULL;
    for(int64_t k = start_bar == NULL ? -1 : start_bar - name - 1; k >= 0 && length_bar == NULL; k--) {
        if(name[k] == '|') {
            length_bar = name + k;
        }
    }
    if(length_bar == NULL) {
        st_errAbort("Paf sequence name is not of the form <name>|<length>|<start> made by faffy chunk: %s", name);
    }
    int64_t chunk_start = parse_chunk_number(start_bar + 1, name);
    *length = parse_chunk_number(length_bar + 1, name);
    *length_bar = '\0';
    *start += chunk_start; *end += chunk_start;
}

static void paf_dechunk(Paf *paf, bool fix_query, bool fix_target) {
     if(fix_query) {
         convertCoordinatesP(&paf->query_name, &paf->query_start, &paf->query_end, &paf->query_length);
     }
     if(fix_target) {
         convertCoordinatesP(&paf->target_name, &paf->target_start, &paf->target_end, &paf->target_length);
     }
 }

int paffy_dechunk_main(int argc, char *argv[]) {
     time_t startTime = time(NULL);

     /*
      * Arguments/options
      */
     char *logLevelString = NULL;
     char *inputFile = NULL;
     char *outputFile = NULL;
     bool fix_query = 1;
     bool fix_target = 1;

     ///////////////////////////////////////////////////////////////////////////
     // Parse the inputs
     ///////////////////////////////////////////////////////////////////////////

     while (1) {
         static struct option long_options[] = { { "logLevel", required_argument, 0, 'l' },
                                                 { "inputFile", required_argument, 0, 'i' },
                                                 { "outputFile", required_argument, 0, 'o' },
                                                 { "query", no_argument, 0, 'q' },
                                                 { "target", no_argument, 0, 't' },
                                                 { "help", no_argument, 0, 'h' },
                                                 { 0, 0, 0, 0 } };

         int option_index = 0;
         int64_t key = getopt_long(argc, argv, "l:i:o:hqt", long_options, &option_index);
         if (key == -1) {
             break;
         }

         switch (key) {
             case 'l':
                 logLevelString = optarg;
                 break;
             case 'i':
                 inputFile = optarg;
                 break;
             case 'o':
                 outputFile = optarg;
                 break;
             case 'q':
                 fix_target = 0;
                 break;
             case 't':
                 fix_query = 0;
                 break;
             case 'h':
                 usage();
                 return 0;
             default:
                 usage();
                 return 1;
         }
     }

     //////////////////////////////////////////////
     //Log the inputs
     //////////////////////////////////////////////

     st_setLogLevelFromString(logLevelString);
     st_logInfo("Input file string : %s\n", inputFile);
     st_logInfo("Output file string : %s\n", outputFile);

     //////////////////////////////////////////////
     // De-chunk the paf
     //////////////////////////////////////////////

     FILE *input = inputFile == NULL ? stdin : fopen(inputFile, "r");
     FILE *output = outputFile == NULL ? stdout : fopen(outputFile, "w");

     Paf *paf;
     int64_t paf_buffer_length = 100;
     char *paf_buffer = st_malloc(sizeof(char) * paf_buffer_length);
     // Only the names and coordinates change, so the cigar is kept as the text it was read as rather than parsed
     // and printed again. That and decoding the names in place took a raw hspZ paf from 77 to 259 MB/s on one core
     while((paf = paf_read_with_buffer(input, 0, &paf_buffer, &paf_buffer_length)) != NULL) {
         paf_check_or_parse_cigar(paf);
         paf_dechunk(paf, fix_query, fix_target);
         paf_check(paf);
         paf_write_with_buffer(paf, output, &paf_buffer, &paf_buffer_length);
         paf_destruct(paf);
     }
     free(paf_buffer);

     //////////////////////////////////////////////
     // Cleanup
     //////////////////////////////////////////////

     if(inputFile != NULL) {
         fclose(input);
     }
     if(outputFile != NULL) {
         st_fclose(output, outputFile);
     }

     st_logInfo("Paffy dechunk is done!, %" PRIi64 " seconds have elapsed\n", time(NULL) - startTime);

     //while(1);
     //assert(0);

     return 0;
 }
