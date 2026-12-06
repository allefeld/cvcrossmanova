classdef CvCrossManova < handle & matlab.mixin.Scalar

    % A `CvCrossManova` object implements the Cross-validated (Cross-)
    % MANOVA algorithm. It combines the data and design matrices
    % encapsulated in a `ModeledData` object with the analysis
    % specifications of one or more `Analysis` objects. If its method
    % `runAnalyses` is called for a set of dependent variables, all
    % specified analyses are performed on these variables concurrently.
    % This enables a more efficient implementation of the algorithm,
    % because partial results shared between analyses only have to be
    % computed once.

    properties
        modeledData     % data and design information, `ModeledData` object
        analyses        % analysis specifications, cell array of `Analysis` objects
        nAnalyses       % number of analyses
    end

    methods

        function obj = CvCrossManova(modeledData, analyses)
            % create `CvCrossManova` object
            %
            % ccm = CvCrossManova(modeledData, analyses)
            %
            % `modeledData` is a `ModeledData` object encapsulating data
            % and design matrices for multiple sessions.
            %
            % `analyses` is a cell array of `Analysis` objects specifying
            % analyses.

            arguments
                modeledData    (1, 1)  ModeledData
                analyses       (:, :)  cell
            end

            % store arguments
            obj.modeledData = modeledData;
            obj.analyses = analyses(:) .';

            % determine number of analyses
            obj.nAnalyses = numel(analyses);
            if ~all(cellfun(@(x) isa(x, 'Analysis'), analyses))
                error("CCM:invalidAnalyses", ...
                    "analyses must contain Analysis objects.")
            end
            if ~all(cellfun(@(x) x.m, analyses) == modeledData.m)
                error("CCM:sessionsMismatch", ...
                    "Number of sessions of modeledData and analyses must match.")
            end

            % check estimability of contrasts w.r.t. design matrices
            [estimability, problems] = obj.checkEstimability();
            if problems
                warning("CCM:notEstimable", "Some contrasts are not estimable.")
                fprintf("Estimability:\n")
                disp(estimability)
            end
        end

        function Ds = runAnalyses(obj, vi, nvargs)
            % run analyses on (a subset of) the dependent variables
            %
            % Ds = ccm.runAnalyses(vi, lambda = 1e-8)
            % Ds = ccm.runAnalyses(lambda = 1e-8)
            %
            % `vi` specifies the variables to be included in the analysis,
            % as column indices into the data matrices `Ys` of
            % `modeledData`. If omitted, all variables are included.
            %
            % The optional `lambda` (from 0 to 1) controls the amount of
            % shrinkage regularization applied to the estimate of the error
            % covariance matrix. The small default value of 10^−8^ is
            % intended to ensure numerical stability, but a
            % larger value may give better results. To estimate the
            % optimal value, use the method `optimizeLambda` with the same
            % parameter `vi`.
            %
            % `Ds` is a cell array of analysis results where each cell
            % corresponds to a cell of `analyses`, either a scalar value or
            % an array of permutation values. Whether a result is an
            % estimate of pattern distinctness *D* or pattern stability
            % *D*^×^ depends on the contrasts of the corresponding analysis
            % and the regressors involved in them.
            %
            % To determine how many values will be included in each of the
            % cells of `Ds` before actually running the analyses, e.g. for
            % preallocation, use the method `nResults`.
            %
            % Throws `CCM:insufficientDf` if the total residual degrees of
            % freedom ∑f are at most p + 3, where p is the number of
            % variables.

            arguments
                obj                    CvCrossManova
                vi             (:, :)  double         = 1 : obj.modeledData.p
                nvargs.lambda  (1, 1)  double         = 1e-8
            end

            % short names to simplify code
            md = obj.modeledData;
            m = md.m;
            lambda = nvargs.lambda;

            % check regularization parameter
            if ~(lambda >= 0 && lambda <= 1)
                error("CCM:invalidLambda", ...
                    "lambda must be a value between 0 and 1.")
            end

            % check degrees of freedom
            if sum(md.fs) - numel(vi) - 3 <= 0
                error("CCM:insufficientDf", ...
                    "Too many variables (%d) for the " ...
                     + "residual degrees of freedom (%d).", ...
                    numel(vi), sum(md.fs))
            end

            % pre-compute inner products
            hXiXis = 0;
            for k = 1 : m
                x = md.hXis{k}(:, vi);      % faster if in variable
                hXiXis = hXiXis + x' * x;
            end

            % estimate error covariance matrix Sigma
            % We estimate such that the inverse is an unbiased estimator
            % of the inverse of the true error covariance matrix.
            hSigma = hXiXis / (sum(md.fs) - numel(vi) - 1);

            % regularization target: scaled identity matrix
            hSigmaTar = eye(numel(vi)) * mean(diag(hXiXis)) / (sum(md.fs) - 2);
            % Because in this case the inverse is the element-wise and
            % therefore 1-dimensional inverse, the correction to the
            % degrees of freedom, − p − 1, becomes − 2.
            clear hXiXis                % release memory

            % regularize towards target
            hSigma = (1 - lambda) * hSigma + lambda * hSigmaTar;
            % The regularization parameter lambda interpolates between the
            % full (lambda = 0) and scaled-identity estimates (lambda = 1).
            clear hSigmaTar          % release memory

            % extract parameter estimates for specified variables and
            % spatially pre-whiten them by dividing by the Cholesky factor
            % of Sigma
            % upper-triangular R = chol(Σ), Σ = R' R
            % Σ⁻¹ = (R' R)⁻¹ = R⁻¹ R'⁻¹
            % B Σ⁻¹ B' = B R⁻¹ R'⁻¹ B' = (B R⁻¹) (B R⁻¹)'
            chol_hSigma = chol(hSigma);
            hBs = cell(1, m);
            for k = 1 : m
                hBs{k} = md.hBetas{k}(:, vi) / chol_hSigma;
            end
            clear hSigma chol_hSigma    % release memory

            % run analyses
            Ds = cell(obj.nAnalyses, 1);
            for i = 1 : obj.nAnalyses
                % short name to simplify code
                an = obj.analyses{i};

                % restrict to involved independent variables
                % dim 1
                riA = find(any(an.CA ~= 0, 2));
                riB = find(any(an.CB ~= 0, 2));

                % pre-compute parameter-effect matrices
                % and design matrix inner products for each session
                hDBAs = cell(1, m);
                hDBs = cell(1, m);
                XXns = cell(1, m);
                for k = 1 : m
                    if any(an.sessionsA(:, k))
                        hDBAs{k} = an.CB(riB, :) * pinv(an.CA(riA, :)) ...
                            * hBs{k}(riA, :);
                    end
                    if any(an.sessionsB(:, k))
                        hDBs{k} = an.CB(riB, :) * pinv(an.CB(riB, :)) ...
                            * hBs{k}(riB, :);
                        x = md.Xs{k}(:, riB);       % faster if in variable
                        XXns{k} = x' * x / md.ns(k);
                    end
                end

                % for each fold and permutation
                nPerms = size(an.perms, 1);
                D = zeros(1, nPerms);
                for l = 1 : an.L
                    A = an.sessionsA(l, :);
                    B = an.sessionsB(l, :);
                    for j = 1 : nPerms
                        perm = double(permute(an.perms(j, :), [1, 3, 2]));

                        % this is "Strategy 1" in the draft
                        mhDBA = mean(cat(3, hDBAs{A}) .* perm(A), 3);
                        mXXn = mean(cat(3, XXns{B}), 3);
                        mhDB = mean(cat(3, hDBs{B}) .* perm(B), 3);
                        D(j) = D(j) + trace(mhDBA' * mXXn * mhDB);
                    end
                end
                Ds{i} = D / an.L;
            end
        end

        function lambda = optimizeLambda(obj, vi)
            % optimize regularization parameter for (a subset of) the dependent variables
            %
            % lambda = ccm.optimizeLambda(vi)
            % lambda = ccm.optimizeLambda()
            %
            % `vi` specifies the variables to be included in the analysis,
            % as column indices into the data matrices `Ys` of
            % `modeledData`. If omitted, all variables are included.
            %
            % `lambda` is the optimal shrinkage regularization parameter, a
            % number between 0 and 1.
            %
            % The optimal value is determined via leave-one-session-out
            % cross-validation. The error covariance matrix is estimated
            % from 'training' and 'validation' sessions, and the latter is
            % whitened using a regularized version of the former. The
            % deviation from the optimal result, the identity matrix, is
            % quantified by the squared error, averaged across matrix
            % elements and cross-validation folds (MSE). The regularization
            % parameter is chosen such that the mean squared error is
            % minimal. Because the 'training' error covariance matrix used
            % for whitening is calculated from less than the full number of
            % samples, `lambda` will likely overestimate the optimum for the
            % actual analysis.
            %
            % Throws `CCM:insufficientDf` if the total residual degrees of
            % freedom for training ∑f − max(f) are at most p + 3, where p
            % is the number of variables.

            arguments
                obj                    CvCrossManova
                vi             (:, :)  double         = 1 : obj.modeledData.p
            end

            % short names to simplify code
            md = obj.modeledData;
            m = md.m;

            % check degrees of freedom
            if sum(md.fs) - max(md.fs) - numel(vi) - 3 <= 0
                error("CCM:insufficientDf", ...
                    "Too many variables (%d) for the " ...
                    + "residual degrees of freedom (%d).", ...
                    numel(vi), sum(md.fs) - max(md.fs))
            end

            % pre-compute inner products
            hXiXis = cell(1, m);
            for k = 1 : m
                x = md.hXis{k}(:, vi);      % faster if in variable
                hXiXis{k} = x' * x;
            end

            % pre-compute 'training' error variance, regularization target,
            % and 'validation' error variance for each fold
            hSigmaA = cell(1, m);
            hSigmaATar = cell(1, m);
            hSigmaB = cell(1, m);
            I = eye(numel(vi));
            for ll = 1 : m
                A = ((1 : m) ~= ll);    % 'training' sessions
                B = ((1 : m) == ll);    % 'validation' session
                % 'training' error variance
                % degrees of freedom for unbiased inverse
                hXiXisA = sum(cat(3, hXiXis{A}), 3);
                hSigmaA{ll} = hXiXisA / (sum(md.fs(A)) - numel(vi) - 1);
                % regularization target, scaled identity matrix
                hSigmaATar{ll} = I * mean(diag(hXiXisA)) / (sum(md.fs(A)) - 2);
                % 'validation' error variance
                % degrees of freedom for unbiased estimate
                hSigmaB{ll} = sum(cat(3, hXiXis{B}), 3) / sum(md.fs(B));
            end

            % objective function
            function MSE = MSEfun(lambda)
                MSE = 0;
                % leave-one-session-out cross-validation
                for l = 1 : m
                    % regularized 'training' error variance
                    hSigmaAReg = (1 - lambda) * hSigmaA{l} + lambda * hSigmaATar{l};
                    % use it to whiten 'validation' error variance,
                    % and compute error
                    cholhSigmaAReg = chol(hSigmaAReg);
                    e = cholhSigmaAReg' \ hSigmaB{l} / cholhSigmaAReg - I;
                    % quantify error using MSE,
                    % equivalent to squared Frobenius norm
                    MSE = MSE + mean(e(:) .^ 2);
                end
                MSE = MSE / m;
            end

            % determine lambda optimal for whitening
            % by minimizing the objective function
            lambda = fminbnd(@MSEfun, 0, 1);
        end

        function nr = nResults(obj)
            % return the number of values returned by `runAnalyses`
            %
            % nr = ccm.nResults()
            %
            % `nr` is an array where each element corresponds to an
            % analysis, and the value specifies the number of results
            % returned for that analysis. For an analysis without
            % permutations, that value is 1; otherwise it is the number of
            % permutations.

            nr = cellfun(@(x) size(x.perms, 1), obj.analyses);
        end

        function [estimability, problems] = checkEstimability(obj)
            % check estimability of all contrasts of all analyses in all sessions
            %
            % [estimability, problems] = ccm.checkEstimability()
            %
            % `estimability` is a table with one row per session and one
            % column per analysis & contrast. 'true' means that the
            % contrast is estimable, 'false' that it is not estimable, '–'
            % that the contrast does not apply to the session.
            %
            % `problems` indicates whether there are any inestimable
            % contrasts (logical).
            %
            % It is not usually necessary to use this method explicitly,
            % because estimability is checked upon creation of a
            % `CvCrossManova` object.

            m = obj.modeledData.m;
            estimability = table('RowNames', ...
                cellfun(@(k) sprintf("session %d", k), num2cell(1 : m)));
            problems = false;   % shared with nested function `est`
            for i = 1 : obj.nAnalyses
                analysis = obj.analyses{i};
                if ~isequal(analysis.CA, analysis.CB)
                    % different contrasts checked in their respective sessions
                    estimability.(sprintf("%d A", i)) = est(...
                        any(analysis.sessionsA, 1), ...
                        analysis.CA);
                    estimability.(sprintf("%d B", i)) = est(...
                        any(analysis.sessionsB, 1), ...
                        analysis.CB);
                else
                    % same contrast checked in all sessions
                    estimability.(sprintf("%d", i)) = est(...
                        any([analysis.sessionsA ; analysis.sessionsB], 1), ...
                        analysis.CA);
                end
            end
            % nested function to check estimability of one contrast over
            % multiple sessions
            function e = est(sessions, C)
                e = repmat("–", m, 1);
                for kk = find(sessions)
                    e(kk) = contrastEstimable(C, obj.modeledData.Xs{kk});
                end
                e = categorical(e);
                problems = problems || ismember("false", e);
            end
        end

        function disp(obj)
            % textually display information about the object
            %
            % ccm.disp()
            %
            % This method overrides Matlab's `disp`, so you can also use
            % `disp(ccm)` or simply `ccm` without semicolon to
            % get the same output.

            % prepare information string
            str = "  CvCrossManova:";
            str = str + sprintf("\n    ModeledData:");
            lines = splitlines(obj.modeledData.disp());
            for j = 2 : numel(lines)
                str = str + sprintf("\n  %s", lines(j));
            end
            for i = 1 : obj.nAnalyses
                str = str + sprintf("\n    Analysis %d:", i);
                lines = splitlines(obj.analyses{i}.disp());
                for j = 2 : numel(lines)
                    str = str + sprintf("\n  %s", lines(j));
                end
            end
            % display information string
            disp(str)
        end

    end

end

% Copyright © 2016–2026 Carsten Allefeld
% SPDX-License-Identifier: GPL-3.0-or-later
