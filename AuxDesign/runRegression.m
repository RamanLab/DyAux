makeFixtures
import matlab.unittest.TestRunner
import matlab.unittest.TestSuite

addpath(genpath(pwd));
suite  = TestSuite.fromFile('tests/testRegression.m');
runner = TestRunner.withTextOutput;
results = run(runner, suite);
table(results)
