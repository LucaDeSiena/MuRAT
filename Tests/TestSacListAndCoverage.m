classdef TestSacListAndCoverage < matlab.unittest.TestCase
    % Checks Murat_listSac (only SAC files, any extension case, non-SAC
    % files reported) and Murat_checkVelocityCoverage (warns when the
    % propagation grid reaches beyond a 3D velocity model).

    properties
        Data
    end

    methods (TestClassSetup)
        function addBin(testCase)
            binDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'bin');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(binDir));
        end
    end

    methods (TestMethodSetup)
        function makeFolder(testCase)
            fixture = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Data = fixture.Folder;
            files = {'a.sac', 'b.SAC', 'saved_traces.txt', '.hidden.sac'};
            for k = 1:numel(files)
                fclose(fopen(fullfile(testCase.Data, files{k}), 'w'));
            end
            mkdir(fullfile(testCase.Data, 'sub.sac'));   % folder, not a file
        end
    end

    methods (Test)
        function listsOnlySacFilesInAnyCase(testCase)
            [full, names, skipped] = Murat_listSac(testCase.Data);
            testCase.verifyEqual(sort(names), {'a.sac'; 'b.SAC'});
            testCase.verifyEqual(numel(full), 2);
            testCase.verifyTrue(all(cellfun(@isfile, full)));
            testCase.verifyEqual(skipped, {'saved_traces.txt'});
        end

        function singleFileGivesCell(testCase)
            delete(fullfile(testCase.Data, 'b.SAC'));
            full = Murat_listSac(testCase.Data);
            testCase.verifyClass(full, 'cell');
            testCase.verifySize(full, [1 1]);
        end

        function emptyFolderGivesEmptyLists(testCase)
            empty = fullfile(testCase.Data, 'empty');
            mkdir(empty);
            [full, names, skipped] = Murat_listSac(empty);
            testCase.verifyEmpty(full);
            testCase.verifyEmpty(names);
            testCase.verifyEmpty(skipped);
            testCase.verifyClass(full, 'cell');
        end

        function noWarningWhenModelCoversGrid(testCase)
            [x, y, z] = modelNodes(-1000, 11000, -1000, 11000, 3000, -21000);
            g = 0:500:10000;
            gap = testCase.verifyWarningFree(@() ...
                Murat_checkVelocityCoverage(x, y, z, g, g, 2000:-500:-20000));
            testCase.verifyEqual(gap.east, 0);
            testCase.verifyEqual(gap.bottom, 0);
        end

        function warnsAndMeasuresGaps(testCase)
            % Model covers x 0-8 km, y 0-10 km, z +1 to -4 km; grid reaches
            % x 10 km and z -8 km, like a small tremor model on a padded grid.
            [x, y, z] = modelNodes(0, 8000, 0, 10000, 1000, -4000);
            g = 0:500:10000;
            testCase.verifyWarning(@() Murat_checkVelocityCoverage( ...
                x, y, z, g, g, 1000:-200:-8000), 'MuRAT:velocityModelCoverage');
            gap = Murat_checkVelocityCoverage(x, y, z, g, g, 1000:-200:-8000);
            testCase.verifyEqual(gap.east, 2000);
            testCase.verifyEqual(gap.bottom, 4000);
            testCase.verifyEqual(gap.west + gap.south + gap.north + gap.top, 0);
        end

        function toleratesHalfGridStep(testCase)
            % 200 m beyond the model with a 500 m step: below half a step.
            [x, y, z] = modelNodes(200, 10000, 0, 10000, 2000, -20000);
            g = 0:500:10000;
            testCase.verifyWarningFree(@() ...
                Murat_checkVelocityCoverage(x, y, z, g, g, 2000:-500:-20000));
        end
    end
end

function [x, y, z] = modelNodes(x0, x1, y0, y1, ztop, zbot)
[X, Y, Z] = ndgrid(linspace(x0, x1, 5), linspace(y0, y1, 5), ...
    linspace(ztop, zbot, 5));
x = X(:); y = Y(:); z = Z(:);
end
