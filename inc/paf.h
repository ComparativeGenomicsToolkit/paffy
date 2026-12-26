/*
 * stPaf.h
 *
 * Functions for manipulating paf alignments.
 */

#ifndef ST_PAF_H_
#define ST_PAF_H_

#include "sonLib.h"

/*
 * The structure of a paf alignment is as follows:
 *
 * PAF (from: https://lh3.github.io/minimap2/minimap2.html) and
 *  (https://github.com/lh3/miniasm/blob/master/PAF.md)
 * 1    string	Query sequence name
 * 2	int	Query sequence length
 * 3	int	Query start coordinate (0-based, inclusive)
 * 4	int	Query end coordinate (0-based, exclusive)
 * 5	char	‘+’ if query/target on the same strand; ‘-’ if opposite
 * 6	string	Target sequence name
 * 7	int	Target sequence length
 * 8	int	Target start coordinate on the original strand (0-based, inclusive)
 * 9	int	Target end coordinate on the original strand (0-based, inclusive)
 * 10	int	Number of matching bases in the mapping
 * 11	int	Number bases, including gaps, in the mapping
 * 12	int	Mapping quality (0-255 with 255 for missing)
 *
 * Tags: (only a subset are supported as indicated below)
 *
 * tp	A	Type of aln: P/primary, S/secondary and I,i/inversion
 * cm	i	Number of minimizers on the chain [NOT SUPPORTED/IGNORED]
 * s1	i	Chaining score [SUPPORTED]
 * s2	i	Chaining score of the best secondary chain [NOT SUPPORTED/IGNORED]
 * NM	i	Total number of mismatches and gaps in the alignment [NOT SUPPORTED/IGNORED]
 * MD	Z	To generate the ref sequence in the alignment [NOT SUPPORTED/IGNORED]
 * AS	i	DP alignment score
 * SA	Z	List of other supplementary alignments [NOT SUPPORTED/IGNORED]
 * ms	i	DP score of the max scoring segment in the alignment [NOT SUPPORTED/IGNORED]
 * nn	i	Number of ambiguous bases in the alignment [NOT SUPPORTED/IGNORED]
 * ts	A	Transcript strand (splice mode only) [NOT SUPPORTED/IGNORED]
 * cg	Z	CIGAR string (only in PAF - this is ordered by the target sequence)
 * cs	Z	Difference string [NOT SUPPORTED/IGNORED]
 * dv	f	Approximate per-base sequence divergence [NOT SUPPORTED/IGNORED]
 * de	f	Gap-compressed per-base sequence divergence [NOT SUPPORTED/IGNORED]
 * rl	i	Length of query regions harboring repetitive seeds [NOT SUPPORTED/IGNORED]
 * tl	i	Tile level of paf in the cactus chainining procedure, as output by paf_tile [SUPPORTED BY CACTUS ONLY]
 * cn   i   Chain id, indicating which chain a paf belongs to, as output by paf_chain [SUPPORTED BY CACTUS ONLY]
 */

typedef enum _cigarOp {
    match = 0,
    query_insert = 1, // substring in the query and not the target
    query_delete = 2, // substring in the target and not the query
    sequence_match = 3, // representing a match of identical bases - represented using an = symbol
    sequence_mismatch = 4 // representing a mismatch - represented using an X symbol
} CigarOp;

// 8-byte element (same bitfield packing, no pointer)
typedef struct _cigar_record {
    int64_t length : 56;
    int64_t op : 8;
} CigarRecord;

// Array container
typedef struct _cigar Cigar;
struct _cigar {
    CigarRecord *recs;   // Contiguous array
    int64_t length;      // Number of active elements
    int64_t start;       // Offset for O(1) prefix trimming
    int64_t capacity;    // Allocated slots in recs
};

static inline int64_t cigar_count(Cigar *c) { return c ? c->length : 0; }
static inline CigarRecord *cigar_get(Cigar *c, int64_t i) { return &c->recs[c->start + i]; }

/*
 * Convert a cigar string into a linked list of cigar operations
 */
Cigar *cigar_parse(char *cigar_string);

/*
 * Cleanup a cigar linked list
 */
void cigar_destruct(Cigar *cigar);

typedef struct _paf {
    char *query_name;
    int64_t query_length;
    int64_t query_start; // Zero-based
    int64_t query_end; // Zero-based
    char *target_name;
    int64_t target_length;
    int64_t target_start; // Zero-based
    int64_t target_end; // Zero-based
    Cigar *cigar; // Ordered by the target sequence, will be NULL if cigar_string is NULL
    char *cigar_string; // The original cigar string, may be NULL if cigar is not NULL
    int64_t score; // the dp alignment score
    int64_t mapping_quality;
    int64_t num_matches;
    int64_t num_bases;
    int64_t tile_level; // this is a special tag created by paf_tile that indicates the "level" of the alignment in the
    // chaining (somewhat like the nesting of chains within nets in ucsc chains and nets).
    int64_t chain_id; // a tag to indicate which chain a paf belongs to
    int64_t chain_score; // a tag to indicate the score the of chain the paf belongs to, uses s1 tag
    bool same_strand; // If 0 then query substring is reverse complement with respect to the target    
    char type; // is 'P' primary / 'S' secondary / 'I' inversion
} Paf;

/*
 * Cleanup the paf record.
 */
void paf_destruct(Paf *paf);

/*
 * Parse a paf from a string.
 */
Paf *paf_parse(char *paf_string, bool parse_cigar_string);

/*
 * Read a PAF alignment record from the given file. Returns NULL if no record available.
 */
Paf *paf_read(FILE *fh, bool parse_cigar_string);

/*
 * Read a PAF alignment record from the given file. Returns NULL if no record available. Sets parse_cigar_string=1
 */
Paf *paf_read2(FILE *fh);

/*
 * Read a PAF alignment record from the given file. Returns NULL if no record available. Uses given string buffer to avoid
 * malloc. Is not thread safe for the given file handle.
 */
Paf *paf_read_with_buffer(FILE *fh, bool parse_cigar_string, char **paf_buffer, int64_t *paf_length_buffer);

/*
 * Prints a paf record
 */
char *paf_print(Paf *paf);

/*
 * Calculate stats from a paf record. Requires that the paf encode mismatches if mismatches are to be accurate
 */
void paf_stats_calc(Paf *paf, int64_t *matches, int64_t *mismatches, int64_t *query_inserts, int64_t *query_deletes,
                    int64_t *query_insert_bases, int64_t *query_delete_bases, bool zero_counts);

/*
 * Prints a human readable alignment view of the paf
 */
void paf_pretty_print(Paf *paf, char *query_seq, char *target_seq, FILE *fh, bool include_alignment);

/*
 * Writes a PAF alignment to the given file.
 */
void paf_write(Paf *paf, FILE *fh);

/*
 * As paf_write, but using a provided buffer to avoid malloc.
 */
void paf_write_with_buffer(Paf *paf, FILE *fh, char **paf_buffer, int64_t *paf_length_buffer);

/*
 * Arrange for standard output to be checked when the program exits.
 *
 * Most subcommands write their result to stdout and leave it to the caller to
 * redirect, and stdio reports a failed write -- a full disk, a quota, a
 * read-only mount -- only by setting an error indicator that nothing is
 * obliged to read.  At normal exit the C library flushes stdout and throws any
 * error away, so without this a truncated file and a complete one are
 * indistinguishable and the tool still exits successfully.  A short PAF is
 * still a valid PAF.
 *
 * Call once, at the top of main.
 */
void paf_check_stdout_at_exit(void);


/*
 * Checks a paf alignment coordinates and cigar are valid, error aborts if not.
 */
void paf_check(Paf *paf);

/*
 * Inverts the query and target in the paf record, including inverting any cigar string.
 */
void paf_invert(Paf *paf);

/*
 * For a paf read with parse_cigar_string=0 by a tool that rewrites its names, coordinates or orientation but not its
 * alignment, such as paffy dechunk and invert. If the cigar string is exactly what paf_write prints for its parse --
 * each op a decimal length without a leading zero and then M, I, D, = or X -- it is kept as it is, and checked, as
 * paf_check would check the parsed cigar, against how many query and target bases the alignment spans, which such a
 * tool does not change (dechunk moves both ends of each by the same amount, invert swaps them as it swaps I and D).
 * Otherwise it is parsed, which rewrites it in that form or error aborts just as reading the paf with
 * parse_cigar_string=1 would have, and is left for paf_check. Either way the paf is then written as the same bytes as
 * if it had been read parsed, without building and re-printing every op, which was most of those tools' work.
 */
void paf_check_or_parse_cigar(Paf *paf);

/*
 * As paf_invert, but also inverts a cigar kept as a string by paf_check_or_parse_cigar.
 */
void paf_invert_with_cigar_string(Paf *paf);

/*
 * Read all the pafs from a file in order.
 */
stList *read_pafs(FILE *paf_file, bool parse_cigar_string);

/*
 * Write a list of pafs to a file in order.
 */
void write_pafs(FILE *paf_file, stList *pafs);

/*
 * Chain a set of pafs into larger alignments
 */
stList *paf_chain(stList *pafs, int64_t (*gap_cost)(int64_t, int64_t, void *), void *gap_cost_params,
                  int64_t max_gap_length, float percentage_to_trim);

/*
 * Gets the number of aligned bases in the alignment between the query
 * and the target according to the cigar alignment.
 */
int64_t paf_get_number_of_aligned_bases(Paf *paf);

/*
 * Removes prefix and suffix aligned bases.
 */
void paf_trim_ends(Paf *paf, int64_t end_bases_to_trim);

/*
 * Removes a given percentage of prefix and suffix aligned bases.
 */
void paf_trim_end_fraction(Paf *paf, float percentage);

/*
 * Breaks up a paf into its set of constituent matches
 */
stList *paf_shatter(Paf *paf);

/*
 * Structure used to represent alignment coverage along a sequence
 */
typedef struct _sequenceCountArray {
    char *name; // Sequence name
    int64_t length; // Sequence length
    uint16_t *counts; // Array of counts, one for each base
} SequenceCountArray;

/*
 * Cleanup a sequence count array
 */
void sequenceCountArray_destruct(SequenceCountArray *seq_count_array);

/*
 * Get a count array for the query sequence of a paf record, creating one if it doesn't exist.
 */
SequenceCountArray *get_alignment_count_array(stHash *seq_names_to_alignment_count_arrays, Paf *paf);

/*
 * Increase the count of alignment coverages for the query bases covered by a paf record.
 */
void increase_alignment_level_counts(SequenceCountArray *seq_count_array, Paf *paf);

typedef struct _interval {
    char *name;
    int64_t start, end, length;
} Interval;

/*
 * Cleanup an interval
 */
void interval_destruct(Interval *interval);

/*
 * Decodes a fasta header into an interval.
 */
Interval *decode_fasta_header(char *fasta_header);

/*
 * Compare intervals;
 */
int cmp_intervals(const void *i, const void *j);

/*
 * Replace M runs with X/= runs indicate the present of matches and mismatches
 */
void paf_encode_mismatches(Paf *paf, char *query_seq, char *target_seq);

/*
 * Replace X/= runs with an M to indicate a gapless alignment
 */
void paf_remove_mismatches(Paf *paf);

/*
 * Move every gap as far left on the target's forward strand as the sequences allow without changing the
 * alignment's columns, so that equivalent indels in a repeat are always written in the same place. Inserts are
 * judged on the query as aligned (reverse complemented on the opposite strand). A gap will not move into the
 * start of the alignment or up against a gap of the other kind, and gaps of the same kind that meet are merged.
 * Coordinates, matches and score are unchanged. =/X encoding, if present, is recomputed. Returns the number of
 * gaps moved.
 */
int64_t paf_left_align(Paf *paf, char *query_seq, char *target_seq);

/*
 * As paf_left_align, but a gap goes to whichever end of the stretch it can slide along makes that stretch read
 * smaller than its reverse complement, rather than always to the left of the target's forward strand (compare
 * canonical k-mers). The choice depends only on the sequence, not on which sequence is the target or which
 * strand the alignment is on, so alignments between any pair of sequences that share a repeat put an indel in
 * it at the same bases, with no reference to orient them by. Returns the number of gap moves made.
 */
int64_t paf_canonical_align(Paf *paf, char *query_seq, char *target_seq);

/*
 * Remove the prefix and suffixes with identity < identity - (score_fraction * identity) of the entire alignment.
 * Max fraction to trim is largest fraction of the alignment to trim as part of a tail.
 */
void paf_trim_unreliable_tails(Paf *paf, float score_fraction, float max_fraction_to_trim);

#endif /* ST_PAF_H_ */

