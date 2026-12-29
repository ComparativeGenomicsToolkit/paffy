/*
 * Released under the MIT license, see LICENSE.txt
 */

#include "CuTest.h"
#include "sonLib.h"

CuSuite* addPafTestSuite(void);
CuSuite* addFastaExtractTestSuite(void);
CuSuite* addFastaChunkAndMergeTestSuite(void);
CuSuite* addPafSplitFileTestSuite(void);
CuSuite* addPafUnitTestSuite(void);
CuSuite* addPafUpconvertTestSuite(void);

int cactusPafRunAllTests(void) {
    CuString *output = CuStringNew();
    CuSuite* suite = CuSuiteNew();

    CuSuiteAddSuite(suite, addFastaExtractTestSuite());
    CuSuiteAddSuite(suite, addFastaChunkAndMergeTestSuite());
    CuSuiteAddSuite(suite, addPafTestSuite());
    CuSuiteAddSuite(suite, addPafSplitFileTestSuite());
    CuSuiteAddSuite(suite, addPafUnitTestSuite());
    CuSuiteAddSuite(suite, addPafUpconvertTestSuite());
    CuSuiteRun(suite);
    CuSuiteSummary(suite, output);
    CuSuiteDetails(suite, output);
    printf("%s\n", output->buffer);
    return suite->failCount > 0;
}

int main(int argc, char *argv[]) {
    if(argc == 2) {
        st_setLogLevelFromString(argv[1]);
    }
    int i = cactusPafRunAllTests();
    //while(1);
    return i;
}
