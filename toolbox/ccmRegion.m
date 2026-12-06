function [Ds, ps, lambdas] = ccmRegion(modelDir, regions, analyses, nvargs)

% run Cross-validated (Cross-) MANOVA on regions
%
% [Ds, ps, lambdas] = ccmRegion(modelDir, regions, analyses, ...
%     wf = true, lambda = 1e-8)
%
% `modelDir` is the directory where the `SPM.mat` file referring to an
% estimated model is located.
%
% `regions` is a cell array of logical region masks specified as
% three-dimensional arrays or filenames.
%
% `analyses` is a cell array of `Analysis` objects specifying analyses.
%
% The optional `wf` specifies whether to apply the whitening and high-pass
% filtering set up in SPM to data and design matrices. It should usually be
% kept at its default value.
%
% The optional `lambda` (from 0 to 1) controls the amount of shrinkage
% regularization applied to the estimate of the error covariance matrix. The
% small default value of 10^−8^ is intended to ensure numerical
% stability, but a larger value may give better results. Use the value
% `NaN` for automatic estimation of the optimal value per region.
%
% `Ds` is a two-dimensional cell array of analysis results. Each cell
% corresponds to the combination of an analysis (rows) and a region
% (columns) and contains either a scalar value or an array of permutation
% values. Whether a result is an estimate of pattern distinctness *D* or
% pattern stability *D*^×^ depends on the contrasts of the corresponding
% analysis and the regressors involved in them.
%
% `ps` is an array with the numbers of voxels contained in each region.
%
% `lambdas` is an array with the shrinkage parameter used for each region,
% either the specified or the estimated value.
%
% A region is skipped if it contains no voxels, or too many voxels for the
% residual degrees of freedom (see [Errors and
% warnings](#errors-and-warnings)). Its results in `Ds` are then
% `NaN`, and the warning `CCM:regionsSkipped` lists the skipped regions. Its
% value in `lambdas` is `NaN` if it contains no voxels or the estimation of
% `lambda` failed.


arguments
    modelDir       (1, :)  char
    regions        (1, :)  cell
    analyses       (1, :)  cell
    nvargs.wf      (1, 1)  logical  = true
    nvargs.lambda  (1, 1)  double   = 1e-8
end

if ~((nvargs.lambda >= 0 && nvargs.lambda <= 1) || isnan(nvargs.lambda))
    error('CCM:invalidLambda', ...
        'lambda must be a value between 0 and 1, or NaN.')
end


fprintf('\nccmRegion\n\n')

% create ModeledData object encapsulating data and design matrices
[modeledData, misc] = ModeledData.fromSPM(modelDir, ...
    regions=regions, wf=nvargs.wf);
nRegions = numel(misc.rmvi);

% create CvCrossManova object implementing analysis
ccm = CvCrossManova(modeledData, analyses);

% compute on regions
fprintf('\ncomputing Cross-validated (Cross-) MANOVA\n')
disp(ccm)
nanResults = arrayfun(@(n) nan(1, n), ccm.nResults(), UniformOutput=false) .';
Ds = repmat(nanResults, 1, nRegions);
lambdas = nan(1, nRegions);
for i = 1 : nRegions
    fprintf('\nanalysing region %d\n', i)
    if isempty(misc.rmvi{i})
        fprintf('  no voxels, analyses skipped\n')
        continue
    end
    lambda = nvargs.lambda;
    if isnan(lambda)
        try
            lambda = ccm.optimizeLambda(misc.rmvi{i});
            fprintf('  optimized lambda is %g\n', lambda)
        catch ME
            if ME.identifier ~= "CCM:insufficientDf"
                rethrow(ME)
            end
            fprintf('  not enough data to optimize lambda, analyses skipped\n')
            continue
        end
    else
        fprintf('  lambda is %g\n', lambda)
    end
    lambdas(i) = lambda;
    try
        Ds(:, i) = ccm.runAnalyses(misc.rmvi{i}, lambda=lambda);
    catch ME
        if ME.identifier ~= "CCM:insufficientDf"
            rethrow(ME)
        end
        fprintf('  not enough data to run analyses\n')
    end
end
clear ccm       % release memory

% warn about skipped regions
skipped = find(cellfun(@(D) isnan(D(1)), Ds(1, :)));
if ~isempty(skipped)
    bts = warning('off', 'backtrace');
    warning('CCM:regionsSkipped', ...
        ['%d of %d regions skipped (%s): no voxels, or too many voxels ' ...
        'for the residual degrees of freedom. Results are NaN.'], ...
        numel(skipped), nRegions, strjoin(string(skipped), ', '))
    warning(bts)
end

% determine number of voxels per region
ps = cellfun(@numel, misc.rmvi) .';


% Copyright © 2015–2026 Carsten Allefeld
% SPDX-License-Identifier: GPL-3.0-or-later
