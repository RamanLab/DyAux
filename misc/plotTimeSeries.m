% Results
resultWT  = CommunityResultsWT;
resultMut = CommunityResultsMut;  % Change to your mutant variable name

% Species names for the legend (E. coli pair shown; swap for the other community)
% nameA = 'Ec A';  nameB = 'Ec B';
nameA = 'So';  nameB = 'Kp';

% Time points
n = 30;
idx = 1:n;

tWT  = resultWT.timearr(idx);
tMut = resultMut.timearr(idx);

% Select carbon source row in medium_nutrient
carbonIdx = 1;  % Change to the index of your carbon source

% Biomass of each species and their mean, (A + B)/2
biomassA_WT   = resultWT.biomassarr(1,idx);
biomassB_WT   = resultWT.biomassarr(2,idx);
meanBiomassWT = (biomassA_WT + biomassB_WT) / 2;

biomassA_Mut   = resultMut.biomassarr(1,idx);
biomassB_Mut   = resultMut.biomassarr(2,idx);
meanBiomassMut = (biomassA_Mut + biomassB_Mut) / 2;

% Colour-blind-safe colours (Okabe-Ito palette)
colorA    = [0.000 0.447 0.698];   % blue
colorB    = [0.902 0.624 0.000];   % orange
colorMean = [0.000 0.620 0.451];   % bluish green
colorBlack = [0 0 0];

% Line widths (thinner than before)
thinWidth = 0.75;      % species lines
meanWidth = 1.25;      % mean line, slightly heavier so it stands out

figure;

%% 1. Biomass vs time
subplot(2,1,1);

% WT (solid)
plot(tWT, biomassA_WT,   '-', 'Color', colorA,    'LineWidth', thinWidth, 'DisplayName', ['WT - ' nameA]);
hold on;
plot(tWT, biomassB_WT,   '-', 'Color', colorB,    'LineWidth', thinWidth, 'DisplayName', ['WT - ' nameB]);
plot(tWT, meanBiomassWT, '-', 'Color', colorMean, 'LineWidth', meanWidth, 'DisplayName', 'WT - mean (A+B)/2');

% Mutant (dashed)
plot(tMut, biomassA_Mut,   '--', 'Color', colorA,    'LineWidth', thinWidth, 'DisplayName', ['Mutant - ' nameA]);
plot(tMut, biomassB_Mut,   '--', 'Color', colorB,    'LineWidth', thinWidth, 'DisplayName', ['Mutant - ' nameB]);
plot(tMut, meanBiomassMut, '--', 'Color', colorMean, 'LineWidth', meanWidth, 'DisplayName', 'Mutant - mean (A+B)/2');

ylabel('Biomass (g/L)');
title('Biomass vs Time');
legend('show', 'Location', 'best');
grid on;
xlim([tWT(1), tWT(end)]);

%% 2. Carbon source vs time
subplot(2,1,2);
colorWT  = [0.000 0.447 0.698];   % blue
colorMut = [0.835 0.369 0.000];   % red

plot(tWT,  resultWT.medium_nutrient(carbonIdx,idx),  '-',  'Color', colorWT, 'LineWidth', thinWidth, 'DisplayName', 'WT');
hold on;
plot(tMut, resultMut.medium_nutrient(carbonIdx,idx), '--', 'Color', colorMut, 'LineWidth', thinWidth, 'DisplayName', 'Mutant');

xlabel('Time (h)');
ylabel('Concentration (mM)');
title('Carbon Source vs Time');
legend('show', 'Location', 'best');
grid on;
xlim([tWT(1), tWT(end)]);
