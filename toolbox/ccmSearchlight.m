function ccmSearchlight(modelDir, radius, analyses, nvargs)

% run Cross-validated (Cross-) MANOVA on searchlight
%
% ccmSearchlight(modelDir, radius, analyses, ...
%     mmUnits = false, wf = true, lambda = 1e-8)
%
% `modelDir` is the directory where the `SPM.mat` file referring to an
% estimated model is located.
%
% `radius` is the radius of the searchlight sphere.
%
% `analyses` is a cell array of `Analysis` objects specifying analyses.
%
% The optional `mmUnits` specifies whether the searchlight radius is in
% voxels or millimeters. By default the value of `radius` is interpreted as
% voxels, while interpretation as mm has to be requested by `mmUnits =
% true`.
%
% The optional `wf` specifies whether to apply the whitening and high-pass
% filtering set up in SPM to data and design matrices. It should usually
% be kept at its default value.
%
% The optional `lambda` (from 0 to 1) controls the amount of shrinkage
% regularization applied to the estimate of the error covariance matrix. The
% small default value of 10^−8^ is intended to ensure numerical
% stability, but a larger value may give better results. Use the value
% `NaN` for automatic estimation of the optimal value per searchlight. This
% is slower; alternatively, a fixed value can be obtained from
% representative data, e.g. as the median of `lambda.nii` from an earlier
% run, or by `ccmRegion` with `lambda = NaN` on a representative region.
%
% Analysis results are written to image files in the same directory
% `modelDir`, with names of the form `spmD_A####_P####.nii`. The number
% following `A` indicates the analysis and the number following `P`
% indicates the permutation. Whether a result is an estimate of pattern
% distinctness *D* or pattern stability *D*^×^ depends on the contrasts of
% the corresponding analysis and the regressors involved in them.
%
% In addition, an image file `VPSL.nii` is written containing the numbers
% of voxels for each searchlight, and a Matlab file
% `ccmSearchlightParams.mat` is written containing a record of the analysis
% parameters. If the shrinkage parameters were automatically estimated,
% they are written to an image file `lambda.nii`.
%
% The searchlight procedure includes a checkpointing mechanism:
% Intermediate results are saved to a file `ccmSearchlightCheckpoint….mat`,
% where `…` stands for a 32-digit hexadecimal checksum of the analysis
% parameters. If a run of `ccmSearchlight` is interrupted, running it again
% recovers partial results from the checkpoint file and continues from there.
% Note that checkpointing only works if *all* analysis parameters remain
% identical. In particular, if the analysis includes randomly selected
% permutations, make sure to initialize Matlab's random number generator
% before the selection.
%
% A searchlight is skipped if it contains too many voxels for the residual
% degrees of freedom (see [Errors and
% warnings](#errors-and-warnings)). Its results are then `NaN`,
% and the warning `CCM:searchlightsSkipped` reports the number of skipped
% searchlights. In `lambda.nii`, `NaN` means that the estimation of `lambda`
% failed.


arguments
    modelDir        (1, :)  char
    radius          (1, 1)  double
    analyses        (1, :)  cell
    nvargs.mmUnits  (1, 1)  logical  = false
    nvargs.wf       (1, 1)  logical  = true
    nvargs.lambda   (1, 1)  double   = 1e-8
end

if ~((nvargs.lambda >= 0 && nvargs.lambda <= 1) || isnan(nvargs.lambda))
    error('CCM:invalidLambda', ...
        'lambda must be a value between 0 and 1, or NaN.')
end


fprintf('\nccmSearchlight\n\n')

% create ModeledData object encapsulating data and design matrices
[modeledData, misc] = ModeledData.fromSPM(modelDir, wf=nvargs.wf);

% create CvCrossManova object implementing
% Cross-validated (Cross-) MANOVA analysis
ccm = CvCrossManova(modeledData, analyses);

% for checkpointing, compute unique filename which encodes parameters:
%   `modelDir`, `radius`, `analyses`, `wf`, `lambda`
%   + SPM.mat & referenced data -> <timestamp of SPM.mat>
params = struct;
params.date = getfield(dir(fullfile(modelDir, 'SPM.mat')), 'date');
params.modelDir = modelDir;
params.radius = radius;
params.analyses = analyses;
params.mmUnits = nvargs.mmUnits;
params.wf = misc.wf;
params.lambda = nvargs.lambda;
% encode parameters as string
if ~exist('gencode.m', 'file')
    addpath(fullfile(spm('dir'), 'matlabbatch'))
end
uid = gencode(params);
uid = sprintf('%s\n', uid{:});
% compute MD5 checksum as hexadecimal string
md5Instance = java.security.MessageDigest.getInstance('MD5');
uid =  md5Instance.digest(unicode2native(uid, 'UTF-8'));
uid = reshape(dec2hex(uid).', 1, 32);
% checkpoint filename
checkpoint = fullfile(modelDir, ['ccmSearchlightCheckpoint' uid '.mat']);

% get prototype searchlight
if nvargs.mmUnits
    PSL = searchlight(radius, misc.mat);
    unit = 'mm';
else
    PSL = searchlight(radius);
    unit = 'voxels';
end

% run searchlight
fprintf('\ncomputing Cross-validated (Cross-) MANOVA\n')
disp(ccm)
fprintf('  running searchlight of radius %g %s (%d voxels)\n', ...
    radius, unit, nnz(PSL))
fprintf('  intermediate results are saved to\n')
fprintf('      %s\n', checkpoint)
if ~isnan(nvargs.lambda)
    fprintf('  lambda is %g\n', nvargs.lambda)
else
    fprintf('  lambda is automatically estimated\n')
end
[res, ps, lambdas] = runSearchlight(checkpoint, PSL, misc.mask, ccm, nvargs.lambda);
nResults = ccm.nResults;
clear ccm        % release memory
if isnan(nvargs.lambda)
    fprintf('  estimated lambdas from %g to %g, median %g\n', ...
        min(lambdas), max(lambdas), median(lambdas, 'omitnan'))
end
nSkipped = nnz(isnan(res{1}(:, 1)));
if nSkipped > 0
    bts = warning('off', 'backtrace');
    warning('CCM:searchlightsSkipped', ...
        ['%d of %d searchlights skipped: too many voxels ' ...
        'for the residual degrees of freedom. Results are NaN.'], ...
        nSkipped, numel(ps))
    warning(bts)
end

% save results
for i = 1 : numel(nResults)
    for j = 1 : nResults(i)
        volume = nan(size(misc.mask));
        volume(misc.mask) = res{i}(:, j);
        fn = fullfile(modelDir, sprintf('spmD_A%04d_P%04d.nii', i, j));
        spmWriteImage(volume, fn, misc.mat, ...
            'descrip', 'pattern distinctness / stability')
    end
end

% save voxels per searchlight as image
volume = nan(size(misc.mask));
volume(misc.mask) = ps;
fn = fullfile(modelDir, 'VPSL.nii');
spmWriteImage(volume, fn, misc.mat, 'descrip', 'voxels per searchlight')

% save shrinkage parameters as image
if isnan(nvargs.lambda)
    volume = nan(size(misc.mask));
    volume(misc.mask) = lambdas;
    fn = fullfile(modelDir, 'lambda.nii');
    spmWriteImage(volume, fn, misc.mat, 'descrip', 'shrinkage parameters')
end

% save analysis parameters
save(fullfile(modelDir, 'ccmSearchlightParams.mat'), '-struct', 'params')


% Copyright © 2013–2026 Carsten Allefeld
% SPDX-License-Identifier: GPL-3.0-or-later
