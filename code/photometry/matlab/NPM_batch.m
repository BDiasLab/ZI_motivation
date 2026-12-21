%% Batch processing for fiber photometry data

clear all %clear everything to start fresh between files

% Select directory containing photometry CSV files
uiwait(msgbox("Select folder containing Photometry Data (.csv) files","Hint","help"))
folderPath = uigetdir('', 'Select folder with photometry data files');
if folderPath == 0
    error('Folder selection cancelled');
end

% Get all CSV files in the directory
fileList = dir(fullfile(folderPath, '*.csv'));
if isempty(fileList)
    error('No CSV files found in the selected folder');
end

% Loop through each file
for fileIdx = 1:length(fileList)
    currentFileName = fileList(fileIdx).name;
    fprintf('Processing file %d of %d: %s\n', fileIdx, length(fileList), currentFileName);
    
    % Create a structure to hold data for this file
    FP = struct();
    FP.file = fullfile(folderPath, currentFileName);
    
    % Import data
    FP.raw = readtable(FP.file); % Imports
    FP.raw = table2array(FP.raw); % Converts from table to matrix
    
    % Find first TTL timestamp to determine start of operant paradigm
    all_ts = find(FP.raw(:,7) == 0); % Find index numbers of all rows where Input0=1 (column 7)
    if isempty(all_ts)
        warning('No TTL timestamps found in file %s. Skipping.', currentFileName);
        continue;
    end
    
    firstts = all_ts(1); % Take the first one - this is still the index number
    startts = FP.raw(firstts,2); % Pull the corresponding timestamp for that row
    
    % Calculate framerate
    framerate = 1/(mean(diff(FP.raw(:,2)))); % Calculate frame rate
    framerate = round(framerate); % Round to nearest integer
    
    % Crop start and end of data
    FP.raw(1:(framerate*10),:) = []; % Removes the first 10s of data
    FP.raw(end - framerate*10 + 1:end, :) = []; % Removes the last 10s
    
    % Get number of channels
    FP.n_channels = length(unique(FP.raw(:,3))); % Extracts number of channels (ie 415, 470, 560)
    
    % Make sure data length is multiple of number of channels
    while mod(length(FP.raw), FP.n_channels) ~= 0
        FP.raw(end,:) = [];
    end
    
    % Create figure for raw signals
    h1 = figure('Name', ['Raw Signals - ' currentFileName]);
    tiledlayout(2,1)
    
    ax1 = nexttile;
    plot(FP.raw(FP.raw(:,3)==2,9))
    title('raw 470')
    ylabel('F (norm mean pixel value)')
    
    ax2 = nexttile;
    plot(FP.raw(FP.raw(:,3)==1,9))
    title('raw 415')
    ylabel('F (norm mean pixel value)')
    
    linkaxes([ax1 ax2],'x')
    
    % Extract relevant data
    FP.data(:,1) = FP.raw(FP.raw(:,3)==2,2); % System time when 470 LED is on
    FP.data(:,2) = (FP.data(:,1)-startts)./60; % Time in elapsed minutes
    FP.data(:,3) = FP.raw(FP.raw(:,3)==2,9); % Photometry data when 470 LED is on
    FP.data(:,4) = FP.raw(FP.raw(:,3)==1,9); % 415 data
    
    % Create figure for fitting and normalization
    h2 = figure('Name', ['Fitting and Normalization - ' currentFileName]);
    tiledlayout(3,1)
    
    % Fit 415 data with biexponential
    ax1 = nexttile;
    temp_x = FP.data(:,1); % x axis= frame number
    FP.fit1 = fit(temp_x, FP.data(:,4), 'exp2'); % Fit raw isosbestic with a biexponential curve
    
    plot(FP.data(:,4)) % Plot raw 415
    hold on
    plot(FP.fit1(temp_x), 'LineWidth', 1) % Overlay fit
    xlabel('frame number')
    ylabel('F (mean pixel value')
    label1 = sprintf('415 data fit with biexponential');
    title(label1)
    
    % Linearly scale fit to 470 data using robustfit
    ax2 = nexttile;
    FP.fit2 = robustfit(FP.fit1(temp_x), FP.data(:,3), 'bisquare'); % Scale using robust fit
    FP.lin_fit = FP.fit1(temp_x)*FP.fit2(2)+FP.fit2(1); % Save resulting scaled fit
    
    plot(FP.data(:,3)) % Plot raw 470
    hold on
    plot(FP.lin_fit, 'LineWidth', 2) % Overlay fit
    xlabel('frame number')
    ylabel('F (mean pixel value')
    label2 = sprintf('linearly scaled biexponential fit over 470 data');
    title(label2)
    
    % Calculate dF/F
    ax3 = nexttile;
    FP.data(:,5) = 100*(FP.data(:,3)-(FP.lin_fit))./(FP.lin_fit); % Divide 470 data by scaled fit
    plot(FP.data(:,5))
    xlabel('frame number')
    ylabel('normalized F (dF/F%)')
    label3 = sprintf('470 divided by scaled fit');
    title(label3)
    
    linkaxes([ax1 ax2 ax3], 'x')
    
    % Save the plot
    plotname = fullfile(folderPath, currentFileName+ "_raw_norm_signal.png");
    saveas(h2, plotname)
    
    % Z-score normalization
    FP.zscore(:,1) = FP.data(:,1); % Keep system time in col 1
    FP.zscore(:,2) = FP.data(:,2); % Time in elapsed min
    FP.zscore(:,3) = zscore(FP.data(:,5)); % Z-scored data
    
    % Process event timestamps
    timestamps(:,1) = FP.raw(:,8); % Digital input 0 column
    timestamps(:,2) = FP.raw(:,2); % System time column
    timestamps(:,3) = (timestamps(:,2)-startts)./60; % Convert time to elapsed minutes
    
    % Determine lever press events
    time_log = logical(timestamps(:,1)');
    eventstart_end(:,1) = strfind(time_log, [0 1])'; % Gives index number of when press starts
    eventstart_end(:,2) = strfind(time_log, [1 0])'; % Gives index number of when press ends
    
    % Skip if no events found
    if isempty(eventstart_end)
        warning('No events found in file %s. Skipping peri-event analysis.', currentFileName);
        clear timestamps time_log
        continue;
    end
    
    % Get timestamps for each event
    for i = 1:length(eventstart_end)
        eventstart_end(i,3) = timestamps(eventstart_end(i,1),3);
        eventstart_end(i,4) = timestamps(eventstart_end(i,2),3);
    end
    
    % Set parameters for peri-event analysis
    FP.bl = 30; % Number of datapoints before event (30FPS = 1s)
    FP.seg_dur = 60; % Number of datapoints after event
    
    % Initialize empty matrix for event-related fluorescence
    FP.ERF = [];
    FP.ERF.data = zeros(FP.bl + FP.seg_dur + 1, length(eventstart_end));
    
    % Extract peri-event data for each event
    for press = 1:length(eventstart_end)
        temp = find(FP.zscore(:,2) >= eventstart_end(press,3)); % Find all FP data indices after timestamp
        
        % Skip this event if no data is found
        if isempty(temp)
            warning('Event %d in file %s is too close to end of recording. Skipping event.', press, currentFileName);
            continue;
        end
        
        temp = temp(1); % Take the first one
        
        % Skip this event if not enough data before or after
        if temp <= FP.bl || temp + FP.seg_dur > size(FP.zscore, 1)
            warning('Not enough data before/after event %d in file %s. Skipping event.', press, currentFileName);
            continue;
        end
        
        % Save peri-event data and normalize to baseline
        FP.ERF.data(:,press) = FP.zscore(temp-FP.bl:temp+FP.seg_dur, 3);
        FP.ERF.data(:,press) = FP.ERF.data(:,press) - mean(FP.ERF.data(1:FP.bl, press));
        
        clear temp
    end
    
    % Calculate framerate and create time vector
    FP.fr = 1/mean(diff(FP.data(:,1))); % Calculate framerate
    FP.ERF_time = linspace(-FP.bl/FP.fr, FP.seg_dur/FP.fr, length(FP.ERF.data)); % Create time vector
    
    % Export data to Excel
    filename = fullfile(folderPath, [currentFileName, ".xlsx"]);
    writematrix(FP.ERF.data, filename, 'Sheet', 'norm_data_light');
    
    % Create and save peri-event plot
    h3 = figure('Name', ['Peri-Event Plot - ' currentFileName]);
    plot(FP.ERF_time, FP.ERF.data);
    hold on
    plot(FP.ERF_time, mean(FP.ERF.data, 2), 'k', 'LineWidth', 1);
    xlabel('Time relative to light (seconds)');
    ylabel('dF/F (z-score)');
    yline(0, 'Color', 'b');
    title([currentFileName, ' Peri-Event Response']);
    xline(0, 'LineWidth', 1);
    
    plotname = fullfile(folderPath, [currentFileName, "_light.png"]);
    saveas(h3, plotname);
    
    % Calculate pre-response and response metrics
    pre_response = zeros(height(eventstart_end), 2);
    response = zeros(height(eventstart_end), 2);
    
    for i = 1:height(eventstart_end)
        pre_response(i,1) = max(FP.ERF.data(1:framerate, i));
        pre_response(i,2) = mean(FP.ERF.data(1:framerate, i));
        
        response(i,1) = max(FP.ERF.data(framerate:framerate*2, i));
        response(i,2) = mean(FP.ERF.data(framerate:framerate*2, i));
    end
    
    % Write response metrics to Excel
    writematrix(pre_response, filename, 'Sheet', 'pre_response_light');
    writematrix(response, filename, 'Sheet', 'response_light2');
    
    % Create summary sheet with key metrics
    summary_data = [mean(response(:,1)), std(response(:,1)), ...
                   mean(response(:,2)), std(response(:,2)), ...
                   mean(pre_response(:,1)), std(pre_response(:,1)), ...
                   mean(pre_response(:,2)), std(pre_response(:,2))];
    
    headers = {'Mean Max Response', 'StdDev Max Response', ...
              'Mean Avg Response', 'StdDev Avg Response', ...
              'Mean Max Pre-Response', 'StdDev Max Pre-Response', ...
              'Mean Avg Pre-Response', 'StdDev Avg Pre-Response'};
    
    summary_table = array2table(summary_data, 'VariableNames', headers);
    writetable(summary_table, filename, 'Sheet', 'Summary');
    
    % Clean up variables for next iteration
    close all
    clear timestamps time_log eventstart_end pre_response response FP 
    
    fprintf('Finished processing %s\n', currentFileName);
end

fprintf('All files processed successfully!\n');