%% plotAccuracy.m
% =========================================================================
% Plots participant accuracy as a raincloud plot: individual data points
% (jittered) plus a kernel density distribution for each condition
% (Overall, Inner, Middle, Outer).
%
% REQUIREMENTS:
%   - accuracy_data.mat saved by accuracy.m
%
% PARAMETERS:
%   accuracy_file  - path to accuracy_data.mat
%   participants   - string array of participant IDs to include, or ["all"]
%                    to use every participant stored in accuracy_data.mat
%   font_name      - font for all text
%   dot_size       - size of individual participant dots
%   dot_alpha      - transparency of dots (0-1)
%   jitter_width   - horizontal spread of jittered dots
%   density_width  - width of the density curve on the plot (data units)
%   n_density_pts  - number of points for kernel density estimation
%
% =========================================================================

%% Settings
clear all; close all; clc

accuracy_file = "<path_to_accuracy_data.mat>";

% Participants to include.
% Use ["all"] to plot every participant saved in accuracy_data.mat,
% or provide a string array of IDs, e.g.:
%   participants = ["AA", "CC", "DD"];
participants = ["AA", "CC", "DD", "EE", "FF", "GG", "HH", "II", "JJ", "KK", "LL", ...
                "NN", "OO", "PP", "QQ", "SS", "TT", "UU", "VV", "XX", "YY"];
% Style
font_name     = 'Nexa-Bold';
dot_size      = 60;
dot_alpha     = 0.7;
jitter_width  = 0.30;
density_width  = 0.35;   % how wide the density shape is (in x-axis units)
density_offset = 0.25;   % gap between dot column centre and start of density
n_density_pts = 200;    % smoothness of the density curve

group_labels = ["Overall", "Inner", "Outer", "Both"];
group_colors = [0.8 0.0 0.0;   % Overall: red
                0.2 0.6 0.9;   % Inner:   blue
                0.9 0.5 0.2;   % Outer:   orange
                0.3 0.75 0.4]; % Both:    green

% Connecting lines between groups.
% connect_groups: [] = none, "all" = every group in order,
%                 or a string array of group labels to connect in that order,
%                 e.g. ["Inner", "Outer", "Both"]
connect_groups     = [];
connect_line_color = [0.5, 0.5, 0.5];  % RGB
connect_line_alpha = 0.3;


%% Load data

load(char(accuracy_file), "accuracy_data");


%% Resolve participants

if isscalar(participants) && participants == "all" %#ok<BDSCI>
    participants_list = accuracy_data.participants;
    disp("Using all " + num2str(length(participants_list)) + " participants: " + strjoin(participants_list, ", "));
else
    participants_list = participants;
    % Verify every requested participant exists in the file
    for k = 1:numel(participants_list)
        if ~any(accuracy_data.participants == participants_list(k))
            error("Participant ""%s"" not found in %s.", participants_list(k), accuracy_file);
        end
    end
    disp("Using " + num2str(numel(participants_list)) + " participants: " + strjoin(participants_list, ", "));
end

% Map requested participants to row indices in accuracy_data
[~, p_idxs] = ismember(participants_list, accuracy_data.participants);

% Assemble into one matrix: n_participants x 4 (overall, inner, middle, outer)
all_acc = [accuracy_data.overall(p_idxs), accuracy_data.per_cue(p_idxs, :)];
n_participants = size(all_acc, 1);
n_groups       = size(all_acc, 2);

x_positions = 1:n_groups;

% Resolve connect_groups to ordered column indices
if isempty(connect_groups)
    connect_idx = [];
elseif isstring(connect_groups) && isscalar(connect_groups) && connect_groups == "all"
    connect_idx = 1:n_groups;
else
    connect_idx = zeros(1, numel(connect_groups));
    for k = 1:numel(connect_groups)
        match = find(lower(group_labels) == lower(connect_groups(k)), 1);
        if isempty(match)
            error("connect_groups value ""%s"" not found in group_labels.", connect_groups(k));
        end
        connect_idx(k) = match;
    end
end


%% Plot

figure("Color", "white", "Position", [100, 100, 750, 550]);
ax = axes(); hold on;

% Fixed jitter per participant so dots align across groups
rng(0);
jitter_all = (rand(n_participants, 1) - 0.5) * jitter_width;

% --- Density fills (drawn first, behind everything) ---
for g = 1:n_groups
    x_center = x_positions(g);
    y_vals   = all_acc(:, g);
    col      = group_colors(g, :);

    valid = ~isnan(y_vals);
    [f, yi] = ksdensity(y_vals(valid), "NumPoints", n_density_pts, ...
                        "BoundaryCorrection", "reflection", ...
                        "Support", [0, 100]);
    f_norm = f(:)' / max(f);
    yi     = yi(:)';

    x_density = x_center + density_offset + f_norm * density_width;
    fill([repmat(x_center + density_offset, 1, numel(yi)), x_density(end:-1:1)], ...
         [yi, yi(end:-1:1)], ...
         col, "FaceAlpha", 0.25, "EdgeColor", col, "LineWidth", 1.2);
end

% --- Connecting lines (drawn above density, below dots) ---
if numel(connect_idx) >= 2
    for p = 1:n_participants
        x_line = x_positions(connect_idx) + jitter_all(p);
        y_line = all_acc(p, connect_idx);
        valid  = ~isnan(y_line);
        if sum(valid) >= 2
            plot(x_line(valid), y_line(valid), "-", ...
                 "Color", [connect_line_color, connect_line_alpha], "LineWidth", 0.8);
        end
    end
end

% --- Dots and summary markers (drawn on top) ---
for g = 1:n_groups
    x_center = x_positions(g);
    y_vals   = all_acc(:, g);
    col      = group_colors(g, :);

    for p = 1:n_participants
        if ~isnan(y_vals(p))
            scatter(x_center + jitter_all(p), y_vals(p), dot_size, col, ...
                    "filled", "MarkerFaceAlpha", dot_alpha, "MarkerEdgeColor", "none");
        end
    end

    % --- Mean line ---
    m = mean(y_vals, "omitnan");
    plot([x_center - 0.12, x_center + density_offset - 0.01], [m, m], "-", ...
         "Color", col, "LineWidth", 2.5);

    % --- Median marker ---
    med = median(y_vals, "omitnan");
    plot(x_center, med, "d", "MarkerSize", 8, ...
         "MarkerFaceColor", col, "MarkerEdgeColor", "white", "LineWidth", 1.2);
end

% --- Axes & labels ---
xlim([0.4, n_groups + 0.7]);
ylim([0, 105]);

xticks(x_positions);
xticklabels(group_labels);

ylabel("Accuracy (%)");
xlabel("Cue Conditions")
title("Participant Accuracy by Cue Condition");

ax.FontSize  = 12;
ax.LineWidth = 1.2;
ax.Box       = "off";
ax.XAxis.TickLength = [0, 0];

try
    ax.FontName = font_name;
catch
end

% --- Legend ---
legend_handles = gobjects(1, n_groups);
for g = 1:n_groups
    legend_handles(g) = patch(NaN, NaN, group_colors(g, :), "FaceAlpha", 0.4, ...
                              "EdgeColor", group_colors(g, :), "DisplayName", group_labels(g));
end
legend(legend_handles, "Location", "southeast", "Box", "off", "FontSize", 11);

hold off;
disp("Done.");
