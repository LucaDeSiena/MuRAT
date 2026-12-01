classdef TestRemoveEmptyFolders < matlab.unittest.TestCase
    % Checks that Murat_removeEmptyFolders removes nested empty folders,
    % keeps non-empty ones and never removes the root folder.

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
            testCase.Root = fullfile(fixture.Folder, 'run');
            mkdir(fullfile(testCase.Root, 'Spike', 'Qc'));         % nested, empty
            mkdir(fullfile(testCase.Root, 'Spike', 'Q'));          % nested, empty
            mkdir(fullfile(testCase.Root, 'Results', 'Q'));        % empty
            mkdir(fullfile(testCase.Root, 'Results', 'Qc'));       % has a file
            fclose(fopen(fullfile(testCase.Root, 'Results', 'Qc', 'a.png'), 'w'));
        end
    end

    methods (Test)
        function removesNestedEmptyFolders(testCase)
            Murat_removeEmptyFolders(testCase.Root);
            testCase.verifyFalse(isfolder(fullfile(testCase.Root, 'Spike')));
            testCase.verifyFalse(isfolder(fullfile(testCase.Root, 'Results', 'Q')));
        end

        function keepsNonEmptyFolders(testCase)
            Murat_removeEmptyFolders(testCase.Root);
            testCase.verifyTrue(isfile(fullfile(testCase.Root, 'Results', 'Qc', 'a.png')));
            testCase.verifyTrue(isfolder(fullfile(testCase.Root, 'Results')));
        end

        function keepsRootEvenIfEmpty(testCase)
            rmdir(fullfile(testCase.Root, 'Results'), 's');
            Murat_removeEmptyFolders(testCase.Root);
            testCase.verifyTrue(isfolder(testCase.Root));
            items = dir(testCase.Root);
            testCase.verifyEmpty(setdiff({items.name}, {'.','..'}));
        end
    end
end
