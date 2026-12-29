#include "paf.h"
#include "CuTest.h"
#include "sonLib.h"

static void write_test_upconvert_fasta(const char *path) {
    FILE *fh = fopen(path, "w");
    assert(fh != NULL);
    fprintf(fh, ">chrT|1000|100\n");
    for (int i = 0; i < 200; i++) {
        fputc('a', fh);
    }
    fputc('\n', fh);
    fclose(fh);
}

static void write_test_upconvert_paf(const char *path) {
    FILE *fh = fopen(path, "w");
    assert(fh != NULL);
    fprintf(fh, "q\t400\t0\t60\t+\tchrT\t1000\t120\t180\t60\t60\t60\n");
    fprintf(fh, "q\t400\t0\t100\t+\tchrT\t1000\t250\t350\t100\t100\t60\n");
    fprintf(fh, "q\t400\t100\t200\t+\tchrT\t1000\t150\t250\t100\t100\t60\n");
    fprintf(fh, "q\t400\t200\t260\t+\tchrUnknown\t500\t10\t70\t60\t60\t60\n");
    fclose(fh);
}

static void test_upconvert_converts_contained_and_keeps_the_rest(CuTest *testCase) {
    const char *fasta = "./tests/temp_upconvert.fa";
    const char *input = "./tests/temp_upconvert_in.paf";
    const char *output = "./tests/temp_upconvert_out.paf";
    write_test_upconvert_fasta(fasta);
    write_test_upconvert_paf(input);

    CuAssertTrue(testCase, st_system("./bin/paffy upconvert %s -i %s -o %s", fasta, input, output) == 0);

    FILE *fh = fopen(output, "r");
    stList *pafs = read_pafs(fh, 0);
    fclose(fh);
    CuAssertIntEquals(testCase, 4, stList_length(pafs));

    Paf *contained = stList_get(pafs, 0);
    CuAssertStrEquals(testCase, "chrT|1000|100", contained->target_name);
    CuAssertTrue(testCase, contained->target_length == 1000);
    CuAssertTrue(testCase, contained->target_start == 20);
    CuAssertTrue(testCase, contained->target_end == 80);
    CuAssertStrEquals(testCase, "q", contained->query_name);
    CuAssertTrue(testCase, contained->query_start == 0);
    CuAssertTrue(testCase, contained->query_end == 60);

    Paf *partial = stList_get(pafs, 1);
    CuAssertStrEquals(testCase, "chrT", partial->target_name);
    CuAssertTrue(testCase, partial->target_length == 1000);
    CuAssertTrue(testCase, partial->target_start == 250);
    CuAssertTrue(testCase, partial->target_end == 350);

    Paf *after_partial = stList_get(pafs, 2);
    CuAssertStrEquals(testCase, "chrT|1000|100", after_partial->target_name);
    CuAssertTrue(testCase, after_partial->target_length == 1000);
    CuAssertTrue(testCase, after_partial->target_start == 50);
    CuAssertTrue(testCase, after_partial->target_end == 150);
    CuAssertTrue(testCase, after_partial->query_start == 100);
    CuAssertTrue(testCase, after_partial->query_end == 200);

    Paf *unknown = stList_get(pafs, 3);
    CuAssertStrEquals(testCase, "chrUnknown", unknown->target_name);
    CuAssertTrue(testCase, unknown->target_length == 500);
    CuAssertTrue(testCase, unknown->target_start == 10);
    CuAssertTrue(testCase, unknown->target_end == 70);

    stList_destruct(pafs);
    st_system("rm -f %s %s %s", fasta, input, output);
}

CuSuite* addPafUpconvertTestSuite(void) {
    CuSuite* suite = CuSuiteNew();
    SUITE_ADD_TEST(suite, test_upconvert_converts_contained_and_keeps_the_rest);
    return suite;
}
