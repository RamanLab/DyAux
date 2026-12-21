% Results
resultWT  = CommunityResultsWT;
resultMut = CommunityResultsMut;  % Change to your mutant variable name

% Time points
n = 40;
idx = 1:n;

tWT  = resultWT.timearr(idx);
tMut = resultMut.timearr(idx);

% Select carbon source row in medium_nutrient
carbonIdx = 1;  % Change to the index of your carbon source

figure;

%% 1. Biomass vs time
subplot(2,1,1);

% WT
plot(tWT, resultWT.biomassarr(1,idx), '-', 'LineWidth', 1.5);
hold on;
plot(tWT, resultWT.biomassarr(2,idx), '-', 'LineWidth', 1.5);

% Mutant
plot(tMut, resultMut.biomassarr(1,idx), '--', 'LineWidth', 1.5);
plot(tMut, resultMut.biomassarr(2,idx), '--', 'LineWidth', 1.5);

ylabel('Biomass (g/L)');
title('Biomass vs Time');
legend('WT - So', 'WT - Kp', ...
       'Mutant - So', 'Mutant - Kp', ...
       'Location', 'best');
grid on;
xlim([tWT(1), tWT(end)]);

%% 2. Carbon source vs time
subplot(2,1,2);

% WT
plot(tWT, resultWT.medium_nutrient(carbonIdx,idx), ...
     '-', 'LineWidth', 1.5);
hold on;

% Mutant
plot(tMut, resultMut.medium_nutrient(carbonIdx,idx), ...
     '--', 'LineWidth', 1.5);

xlabel('Time (h)');
ylabel('Concentration (mM)');
title('Carbon Source vs Time');
legend('WT', 'Mutant', 'Location', 'best');
grid on;
xlim([tWT(1), tWT(end)]);

% sgtitle('Wild-type vs Mutant Community Dynamics in \it{E.coli - E.coli} \rm{community}');
% sgtitle('Wild-type vs Mutant Community Dynamics in \it{S.oneidensis - K.pneumoniae} \rm{community}');
