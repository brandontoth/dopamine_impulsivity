% Programmer: BA Toth

% Date: June 2021

% Purpose: script to handle output parameters from the rPVT as well as
% align these parameters with photometry signals

clear, clc, close all

% CHANGE
animal_ID   = '5s_E_1_250514_triggers_da_BT264';

% define file locations
user    = getenv('USERPROFILE');
rootDir = [user  '\University of Michigan Dropbox' ...
    '\MED-burgesslab\BurgessLab_data_transfer\Brandon\2 Vigilance\'];
cd(rootDir)

[nidaq_name, nidaq_folder] = uigetfile('', 'Choose NIDAQ file', '*.*');
NIDAQ = fullfile(nidaq_folder, nidaq_name);         

[file_name, file_folder]   = uigetfile('', 'Choose CSV file', '*.*');
filePath = fullfile(file_folder, file_name);

% constant declaration
baselineAdjustment = 0.1;
cutTime            = 10000;
Fs                 = 1000;
trialPeriod        = 5;
percentile         = 10;
ttlChannel         = 3;
times = cell(1, 1); % put omission data here

data_folder = [user '\University of Michigan Dropbox\MED-burgesslab\' ...
    'BurgessLab_data_transfer\Brandon\2 Vigilance\3 spring 2024\delay\old'];

% load NIDAQ data
load(NIDAQ);figure;plot(data(:, 3))

% load FP
[photoName, photofolder] = uigetfile({[rootDir '\*.*']}, 'Select PPD'); % select ppd of interest
photoPath = fullfile(photofolder, photoName);                                   % generate file path

photoFile = import_ppd(photoPath); % load data

% assign data to respective variables
photoRight = photoFile.analog_1;
photoLeft  = photoFile.analog_2;
digSync1   = photoFile.digital_1;
fs = photoFile.sampling_rate;

% plot
figure; plot(smooth(photoRight, 20), 'r'); hold on; plot(smooth(photoLeft, 20), 'k');

% Resample FP data to match NIDAQ
photoRightElongated = resample(photoRight, 1000, fs);
photoLeftElongated  = resample(photoLeft,  1000, fs);
digSyncElongated    = resample(+digSync1,  1000, fs);
%
% Sync FP to NIDAQ and plot 
% align FP and NIDAQ data, returns z-scored dFF trace
% [~, zPhotoSyncRight] = syncPhotoToEEG(digSyncElongated, data(:, 2), photoRightElongated, baselineAdjustment);
[isos,dff,z_fp_sig] = align_fp_w_isos(digSyncElongated, data(:, 2), photoRightElongated, photoLeftElongated, baselineAdjustment);
%%
% align CSV to NIDAQ
fedData  = alignNIDAQ(filePath, data, ttlChannel);

% cut around relevant task events
% triggers      = getFedTriggers(fedData, timeStamps, zPhotoSyncRight, cutTime, Fs);
[src, triggers_isos] = getFedTriggers(fedData, timeStamps, z_fp_sig, cutTime, Fs);

% plot everything
% plotAllVigilanceOutcomesWithFP(triggers,cutTime,'','',0,'No isos',Fs)
new_vigilance_plot(triggers_isos, 'PVT', [-1 3], 'plot')
src.signal = z_fp_sig;

save(horzcat(data_folder, '\', animal_ID, '_src', '.mat'), 'src');

save(horzcat(data_folder, '\', animal_ID, '.mat'), 'triggers_isos');

%% get basic parameters from CSV
% grab CSV file 
user    = getenv('USERPROFILE');
csvLoc  = [user '\University of Michigan Dropbox\MED-burgesslab\' ...
    'BurgessLab_data_transfer\Brandon\2 Vigilance\4 spring 2025\0 CSVs'];
[csvName, csvFolder] = uigetfile({[csvLoc '\*.*']}, 'Select CSV');
csvPath = fullfile(csvFolder, csvName); 

% reformat datetime to avoid warnings
% opts    = detectImportOptions(csvPath);
% getvaropts(opts, 'MM_DD_YYYYHh_mm_ss');
% opts    = setvaropts(opts, 'MM_DD_YYYYHh_mm_ss', 'InputFormat', 'MM/dd/uuuu HH:mm:ss');
% warning('off', 'all')

% load table and set columns to categorical variables
warning('off', 'all')
data = readtable(csvPath, "VariableNamingRule", "preserve");
data.Active_Poke = categorical(data.Active_Poke);
data.Event       = categorical(data.Event);
warning('on', 'all')
 
% print vigilance parameters of interest
vigilanceData = vigilanceParameters(data, 30);
output        = {vigilanceData.avgPokeDuration; vigilanceData.avgRetrievalTime; ...
    vigilanceData.avgCorrectLatency; vigilanceData.accuracy; vigilanceData.engagment; ...
    vigilanceData.prematureRate; vigilanceData.pokePreference; vigilanceData.omissions}';

%% plotting stuff
test = nan(1, length(z_fp_sig));
for i = 1:length(fedData.datetimeSync) - 1 % edge case for when two events have the same time
    if fedData.datetimeSync(i) == fedData.datetimeSync(i + 1)
        fedData.datetimeSync(i + 1) = fedData.datetimeSync(i + 1) + 1;
    end
end

j = 1;
for i = 1:length(test)
    if i == round(fedData.datetimeSync(j))
        if fedData.event(j) == "Tone"
            test(i) = 0;
        elseif contains(fedData.event(j), "light")
            test(i) = 1;
        elseif fedData.event(j) == "Right" || fedData.event(j) == "Left"
            test(i) = 2;
        elseif fedData.event(j) == "Pellet"
            test(i) = 3;
        end
        j = j + 1; 
    end
end

figure;
plot(smooth(z_fp_sig,1000), 'b')
hold on;
plot(test, 'o')
plot(spontaneous*4, 'r')
% plot(zscore(align_velo),'k')
ylim([-3 5])

%% playing w omissions

look_idx = nan(size(times, 1), 1);
miss_idx = nan(size(times, 1), 1);
late_idx = nan(size(times, 1), 1);

for i = 1:size(times, 1)-2
    if contains(times(i, 1), 'looking')
        look_idx(i) = cell2mat(times(i, 2));
    elseif contains(times(i, 1), 'missed')
        miss_idx(i) = cell2mat(times(i, 2));
    else
        late_idx(i) = cell2mat(times(i, 2));
    end
end

look_idx = rmmissing(look_idx);
miss_idx = rmmissing(miss_idx);
late_idx = rmmissing(late_idx);

figure;
shadedErrorBar([], triggers_isos.triggerOmittedLight(miss_idx, :), {@mean, @(x) std(x) / sqrt(size(x, 1))}, 'lineProps', 'r');
shadedErrorBar([], triggers_isos.triggerOmittedLight(look_idx, :), {@mean, @(x) std(x) / sqrt(size(x, 1))}, 'lineProps', 'b');
shadedErrorBar([], triggers_isos.triggerOmittedLight(late_idx, :), {@mean, @(x) std(x) / sqrt(size(x, 1))}, 'lineProps', 'g');
xlim([0 length(triggers_isos.triggerCorrectLight)]);
pbaspect([1 1 1])
xline(cutTime, 'Color',[1 1 1] * 0.7,'LineStyle',':', 'LineWidth', 1);
xt = get(gca, 'xtick');
set(gca, 'XTick', xt, 'xticklabel', (xt - cutTime) / Fs)
ylabel('Omission')
title('Light', 'FontWeight', 'normal')
legend('miss','look','late')

omit.miss = triggers_isos.triggerOmittedLight(miss_idx, :);
omit.look = triggers_isos.triggerOmittedLight(look_idx, :);
omit.late = triggers_isos.triggerOmittedLight(late_idx, :);

save(horzcat(data_folder, '\', animal_ID, '.mat'), 'omit'); 

%%
figure;
shadedErrorBar([], omit.miss(:,1:100:end), {@mean, @(x) std(x) / sqrt(size(x, 1))}, 'lineProps', 'r');
shadedErrorBar([], omit.look(:,1:100:end), {@mean, @(x) std(x) / sqrt(size(x, 1))}, 'lineProps', 'b');
shadedErrorBar([], omit.late(:,1:100:end), {@mean, @(x) std(x) / sqrt(size(x, 1))}, 'lineProps', 'g');
xlim([0 200]);
pbaspect([1 1 1])
xline(100, 'Color',[1 1 1] * 0.7,'LineStyle',':', 'LineWidth', 1);
xt = get(gca, 'xtick');
set(gca, 'XTick', xt, 'xticklabel', (xt - 100) / 10)
ylabel('Omission')
title('Light', 'FontWeight', 'normal')
legend('miss','look','late')
ylim([-0.5 1])
set(gcf,'renderer','painters')

%%
for i=1:size(omit.miss,1); omit.miss(i,:)=omit.miss(i,:)-mean(omit.miss(i,1:10000)); end
for i=1:size(omit.look,1); omit.look(i,:)=omit.look(i,:)-mean(omit.look(i,1:10000)); end
for i=1:size(omit.late,1); omit.late(i,:)=omit.late(i,:)-mean(omit.late(i,1:10000)); end

%%
for i=1:size(omit.look,1); look(i)=mean(omit.look(i,10000:15000)); end
for i=1:size(omit.miss,1); miss(i)=mean(omit.miss(i,10000:15000)); end
for i=1:size(omit.late,1); late(i)=mean(omit.late(i,10000:15000)); end