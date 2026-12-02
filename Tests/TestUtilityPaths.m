classdef TestUtilityPaths < matlab.unittest.TestCase
    % Checks that Murat_utilityPaths keeps utility folders wherever the
    % repository is (e.g. /private/tmp on macOS, or inside a hidden
    % folder), and excludes hidden and 'private' folders inside it.

    properties
        Root
    end

    methods (TestClassSetup)
        function addBin(testCase)
            binDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'bin');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(binDir));
        end
    end

    methods (TestMethodSetup)
        function makeTree(testCase)
            fixture = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture);
            % Repository placed below folders named 'private' and '.hidden'
            testCase.Root = fullfile(fixture.Folder, 'private', '.hidden', ...
                'MuRAT', 'Utilities_Matlab');
            makeMFile(fullfile(testCase.Root, 'MatSAC'));
            makeMFile(fullfile(testCase.Root, 'regtu'));
            makeMFile(fullfile(testCase.Root, 'regtu', 'private'));
            makeMFile(fullfile(testCase.Root, '.git', 'hooks'));
            mkdir(fullfile(testCase.Root, 'NoMFiles'));
        end
    end

    methods (Test)
        function keepsFoldersBelowPrivateOrHiddenParents(testCase)
            addList = Murat_utilityPaths(testCase.Root);
            testCase.verifyTrue(any(strcmp(addList, fullfile(testCase.Root, 'MatSAC'))));
            testCase.verifyTrue(any(strcmp(addList, fullfile(testCase.Root, 'regtu'))));
        end

        function excludesHiddenPrivateAndEmptyFolders(testCase)
            addList = Murat_utilityPaths(testCase.Root);
            testCase.verifyFalse(any(contains(addList, fullfile('regtu', 'private'))));
            testCase.verifyFalse(any(contains(addList, '.git')));
            testCase.verifyFalse(any(contains(addList, 'NoMFiles')));
            testCase.verifyNumElements(addList, 2);
        end
    end
end

function makeMFile(folder)
mkdir(folder);
fclose(fopen(fullfile(folder, 'f.m'), 'w'));
end
