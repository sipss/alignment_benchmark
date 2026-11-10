function R = evaluate_peak_correspondence( ...
    estimated_warps, ...
    sample_peak_positions, ...
    reference_peak_positions, ...
    axis_values, ...
    opts)
%EVALUATE_PEAK_CORRESPONDENCE
% Evaluate preservation of known peak correspondences after alignment.
%
% Peak assignment is based only on aligned temporal position.
% True peak identity is used only after assignment to quantify agreement
% and recovery.
%
% Inputs
% ------
% estimated_warps
%   n_samples x n_time matrix containing sample-to-reference warps.
%
% sample_peak_positions
%   n_samples x n_classes matrix containing the original position of each
%   known peak class in each sample.
%
% reference_peak_positions
%   Reference position of each peak class.
%
% axis_values
%   Original chromatographic time axis.
%
% opts.min_class_count
%   Minimum number of assigned peaks required to calculate dispersion for
%   one class. Default = 1.
%
% opts.evaluation_classes
%   Optional subset of true peak classes used to calculate agreement,
%   recovery and median dispersion. Peak assignment itself always uses the
%   complete set of reference classes.
%
%   If omitted, all classes are evaluated.

    if nargin < 5 || isempty(opts)
        opts = struct;
    end

    if ~isfield(opts,'min_class_count') || ...
            isempty(opts.min_class_count)

        opts.min_class_count = 1;

    end

    axis_values = ...
        axis_values(:)';

    reference_peak_positions = ...
        reference_peak_positions(:)';

    n_classes = ...
        numel(reference_peak_positions);

    %% --------------------------------------------------------------------
    % Classes included in reported evaluation
    % ---------------------------------------------------------------------

    if ~isfield(opts,'evaluation_classes') || ...
            isempty(opts.evaluation_classes)

        evaluation_classes = ...
            1:n_classes;

    else

        evaluation_classes = ...
            opts.evaluation_classes(:)';

        assert( ...
            all(isfinite(evaluation_classes)) && ...
            all(evaluation_classes == round(evaluation_classes)) && ...
            all(evaluation_classes >= 1) && ...
            all(evaluation_classes <= n_classes), ...
            'Invalid evaluation_classes.');

        evaluation_classes = ...
            unique(evaluation_classes,'stable');

    end

    %% --------------------------------------------------------------------
    % Input checks
    % ---------------------------------------------------------------------

    n_samples = ...
        size(sample_peak_positions,1);

    assert( ...
        size(sample_peak_positions,2) == n_classes, ...
        ['Number of columns in sample_peak_positions must match ' ...
         'reference_peak_positions.']);

    assert( ...
        size(estimated_warps,1) == n_samples, ...
        'Number of warps must match number of samples.');

    assert( ...
        size(estimated_warps,2) == numel(axis_values), ...
        'Warp length must match axis_values.');

    assert( ...
        all(diff(reference_peak_positions) > 0), ...
        'Reference peak positions must be strictly increasing.');

    assert( ...
        opts.min_class_count >= 1 && ...
        opts.min_class_count == round(opts.min_class_count), ...
        'min_class_count must be a positive integer.');

    %% --------------------------------------------------------------------
    % Acceptance windows around reference peak classes
    %
    % The window of each class is defined from its nearest neighbouring
    % class. These windows are constructed from ALL classes, independently
    % of evaluation_classes.
    % ---------------------------------------------------------------------

    class_halfwidth = ...
        nan(1,n_classes);

    if n_classes == 1

        error( ...
            'At least two reference peak classes are required.');

    end

    class_halfwidth(1) = ...
        0.5 * ...
        (reference_peak_positions(2) - ...
         reference_peak_positions(1));

    class_halfwidth(end) = ...
        0.5 * ...
        (reference_peak_positions(end) - ...
         reference_peak_positions(end-1));

    for k = 2:n_classes-1

        left_spacing = ...
            reference_peak_positions(k) - ...
            reference_peak_positions(k-1);

        right_spacing = ...
            reference_peak_positions(k+1) - ...
            reference_peak_positions(k);

        class_halfwidth(k) = ...
            0.5 * min(left_spacing,right_spacing);

    end

    class_lower = ...
        reference_peak_positions - class_halfwidth;

    class_upper = ...
        reference_peak_positions + class_halfwidth;

    %% --------------------------------------------------------------------
    % Transform known sample peak positions through estimated warps
    % ---------------------------------------------------------------------

    aligned_peak_positions = ...
        nan(n_samples,n_classes);

    for i = 1:n_samples

        w = ...
            estimated_warps(i,:);

        for k = 1:n_classes

            p = ...
                sample_peak_positions(i,k);

            if ~isfinite(p)
                continue;
            end

            aligned_peak_positions(i,k) = ...
                interp1( ...
                    axis_values, ...
                    w, ...
                    p, ...
                    'linear', ...
                    NaN);

        end

    end

    %% --------------------------------------------------------------------
    % Assign transformed peaks to reference classes
    %
    % Assignment uses only aligned position.
    % ---------------------------------------------------------------------

    assigned_class = ...
        nan(n_samples,n_classes);

    for i = 1:n_samples

        preliminary_assignment = ...
            nan(1,n_classes);

        for k = 1:n_classes

            p = ...
                aligned_peak_positions(i,k);

            if ~isfinite(p)
                continue;
            end

            candidates = ...
                find( ...
                    p >= class_lower & ...
                    p <= class_upper);

            if isempty(candidates)
                continue;
            end

            [~,best_idx] = ...
                min(abs( ...
                    p - ...
                    reference_peak_positions(candidates)));

            preliminary_assignment(k) = ...
                candidates(best_idx);

        end

        %% ---------------------------------------------------------------
        % Resolve duplicate assignments
        %
        % If several peaks are assigned to the same reference class,
        % retain only the one closest to that class centre.
        % ---------------------------------------------------------------

        for c = 1:n_classes

            candidates = ...
                find(preliminary_assignment == c);

            if isempty(candidates)
                continue;
            end

            if numel(candidates) == 1

                assigned_class(i,candidates) = ...
                    c;

            else

                distances = ...
                    abs( ...
                        aligned_peak_positions(i,candidates) - ...
                        reference_peak_positions(c));

                [~,best_idx] = ...
                    min(distances);

                winner = ...
                    candidates(best_idx);

                assigned_class(i,winner) = ...
                    c;

            end

        end

    end

    %% --------------------------------------------------------------------
    % Full confusion matrix
    %
    % Rows    = known true classes
    % Columns = classes assigned from aligned position
    % ---------------------------------------------------------------------

    confusion_matrix = ...
        zeros(n_classes,n_classes);

    unmatched_by_true_class = ...
        zeros(1,n_classes);

    for true_class = 1:n_classes

        for i = 1:n_samples

            assigned = ...
                assigned_class(i,true_class);

            if isfinite(assigned)

                confusion_matrix( ...
                    true_class,assigned) = ...
                    confusion_matrix( ...
                        true_class,assigned) + 1;

            else

                unmatched_by_true_class(true_class) = ...
                    unmatched_by_true_class(true_class) + 1;

            end

        end

    end

    %% --------------------------------------------------------------------
    % Agreement and recovery for requested evaluation classes
    % ---------------------------------------------------------------------

    n_correct = 0;
    n_detected = 0;

    for true_class = evaluation_classes

        assignments = ...
            assigned_class(:,true_class);

        n_detected = ...
            n_detected + ...
            sum(isfinite(assignments));

        n_correct = ...
            n_correct + ...
            sum(assignments == true_class);

    end

    n_reference = ...
        n_samples * numel(evaluation_classes);

    if n_detected > 0

        agreement = ...
            n_correct / n_detected;

    else

        agreement = ...
            NaN;

    end

    if n_reference > 0

        recovery = ...
            n_correct / n_reference;

    else

        recovery = ...
            NaN;

    end

    %% --------------------------------------------------------------------
    % Full class-wise positional dispersion
    %
    % This preserves the original all-class diagnostic.
    % Peaks are grouped according to their ASSIGNED class.
    % ---------------------------------------------------------------------

    class_dispersion = ...
        nan(1,n_classes);

    class_count = ...
        zeros(1,n_classes);

    for assigned = 1:n_classes

        positions = [];

        for true_class = 1:n_classes

            idx = ...
                assigned_class(:,true_class) == assigned;

            positions = ...
                [ ...
                    positions; ...
                    aligned_peak_positions(idx,true_class) ...
                ]; %#ok<AGROW>

        end

        positions = ...
            positions(isfinite(positions));

        class_count(assigned) = ...
            numel(positions);

        if numel(positions) >= opts.min_class_count

            centre = ...
                median(positions);

            class_dispersion(assigned) = ...
                1.4826 * ...
                median(abs(positions-centre));

        end

    end

    %% --------------------------------------------------------------------
    % Positional dispersion for requested evaluation subset
    %
    % Only true classes belonging to evaluation_classes contribute.
    % They remain grouped by their assigned class.
    % ---------------------------------------------------------------------

    evaluation_class_dispersion = ...
        nan(1,n_classes);

    evaluation_class_count = ...
        zeros(1,n_classes);

    for assigned = evaluation_classes

        positions = [];

        for true_class = evaluation_classes

            idx = ...
                assigned_class(:,true_class) == assigned;

            positions = ...
                [ ...
                    positions; ...
                    aligned_peak_positions(idx,true_class) ...
                ]; %#ok<AGROW>

        end

        positions = ...
            positions(isfinite(positions));

        evaluation_class_count(assigned) = ...
            numel(positions);

        if numel(positions) >= opts.min_class_count

            centre = ...
                median(positions);

            evaluation_class_dispersion(assigned) = ...
                1.4826 * ...
                median(abs(positions-centre));

        end

    end

    dispersion_values = ...
        evaluation_class_dispersion(evaluation_classes);

    dispersion_values = ...
        dispersion_values(isfinite(dispersion_values));

    if isempty(dispersion_values)

        median_dispersion = ...
            NaN;

    else

        median_dispersion = ...
            median(dispersion_values);

    end

    %% --------------------------------------------------------------------
    % Output
    % ---------------------------------------------------------------------

    R = struct;

    R.agreement = ...
        agreement;

    R.recovery = ...
        recovery;

    R.median_dispersion = ...
        median_dispersion;

    R.evaluation_classes = ...
        evaluation_classes;

    R.n_correct = ...
        n_correct;

    R.n_detected = ...
        n_detected;

    R.n_reference = ...
        n_reference;

    R.confusion_matrix = ...
        confusion_matrix;

    R.unmatched_by_true_class = ...
        unmatched_by_true_class;

    R.class_dispersion = ...
        class_dispersion;

    R.class_count = ...
        class_count;

    R.evaluation_class_dispersion = ...
        evaluation_class_dispersion;

    R.evaluation_class_count = ...
        evaluation_class_count;

    R.aligned_peak_positions = ...
        aligned_peak_positions;

    R.assigned_class = ...
        assigned_class;

    R.class_halfwidth = ...
        class_halfwidth;

    R.class_lower = ...
        class_lower;

    R.class_upper = ...
        class_upper;

end