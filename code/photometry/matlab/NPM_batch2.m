
%NOTE: I tailored this code to the format of the data you provided for the
%install. The initial formatting will likely need to be adjusted as you do
%different types of experiments

%% import data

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

for fileIdx = 1:length(fileList)

% run this section to import data
    %fileIdx= 3
    currentFileName = fileList(fileIdx).name;
 
    fprintf('Processing file %d of %d: %s\n', fileIdx, length(fileList), currentFileName);
    FP.file = fullfile(folderPath, currentFileName);
    FP.raw = readtable(FP.file); %imports
    FP.raw = table2array(FP.raw); %converts from table to matrix
    %% clean things up a bit
    
    % Keep header and every 4th line of data
    %header = FP.raw(1,:); % Save header
    %data = FP.raw(2:end,:); % Get data without header
    %selectedRows = data(1:3:end,:); % Keep every 4th row of data
    %FP.raw = [header; selectedRows];
    
    %first we will use the first TTL timestamp to determine the start of the
    %operant paradigm
    all_ts=find(FP.raw(:,8)==0)%find the index numbers of all rows where Input0=1 (column 7)
    firstts=all_ts(1)%take the first one- this is still the index number
    startts=FP.raw(firstts,2)%and pull the corresponding timestamp for that row
    
    %next we crop the start of the data, this is an optional but recommended
    %step that improves curve fitting later on. it also removes the
    %initialization frame at the beginning
    
    framerate=1/(mean(diff(FP.raw(:,2))))%first calculate frame rate
    framerate=round(framerate)%it will never be a perfect integer when you calculate it so we round to nearest integer
    
    FP.raw(1:(framerate*10),:) = []; %removes the first 15 s of data calculated using frame rate
    FP.raw(end - framerate*10 + 1:end, :) = [];
    
    %ensure equal number of frames for each channel
    FP.n_channels = length(unique(FP.raw(:,3))); %extracts number of channels (ie 415, 470, 560)
    
    while mod(length(FP.raw),FP.n_channels) ~= 0
        FP.raw(end,:) = [];
    end
    
    %% plot deinterleaved raw data to evaluate the raw signal. we deinterleave based
    %on the frame flags in column 3. 
    % flags are as follows: 1=415, 2=470, 4=560
    %note: tilelayout allows us to link the x axes of the two graphs so you can
    %zoom in on putative motion artifacts
    
    
    figure
    tiledlayout(2,1)
    
    ax1=nexttile 
    plot(FP.raw(FP.raw(:,3)==2,9))
    title('raw 470')
    ylabel('F (norm mean pixel value)')
    
    ax2=nexttile 
    plot(FP.raw(FP.raw(:,3)==1,9))
    title('raw 415')
    ylabel('F (norm mean pixel value)')
    
    linkaxes([ax1 ax2],'x')
    
    %% curve fit data to correct for photobleaching and signal decay
    
    %order of operations:
    %1) deinterleave data by flag (LED) and save into a matrix
    %2) fit isosbestic signal with a biexponential decay -- the shape of this
    %decay is a good approximation of the CONCENTRATION of GCaMP molecules
    %underneath your fiber. it decreases as the tissue photobleaches. to adjust for this, we:
    %3) linearly scale the fitted decay to the 470 data using robust fit
    %4) subtract the scaled fit from the raw 470, then divide by the scaled fit
    %to get a corrected signal (dF/F). we also multiply by 100 to give Df/F %
    
    
    %step 1: deinterleave data and save into new matrix
    FP.data(:,1) = FP.raw(FP.raw(:,3)==2,2); %system time when 470 LED is on
    FP.data(:,2) = (FP.data(:,1)-startts)./60 %time in elapsed minutes
    FP.data(:,3) = FP.raw(FP.raw(:,3)==2,9); %photometry data when 470 LED is on
    FP.data(:,4) = FP.raw(FP.raw(:,3)==1,9); %415 data
    
    
    figure
    tiledlayout(3,1)
    ax1 = nexttile;
    
    temp_x = FP.data(:,1); %x axis= frame number
    FP.fit1 = fit(temp_x,FP.data(:,4),'exp2'); %fit raw isosbestic with a biexponential curve.
    % now since the correct column containing 415 data will vary
    %we replace col number with formula (2*i)+2 to give us the correct col for
    %each mouse
    plot(FP.data(:,4)) %plot raw 415
    hold on
    plot(FP.fit1(temp_x),'LineWidth',1) %overlay fit
    xlabel('frame number')
    ylabel('F (mean pixel value')
    label1=sprintf('%d 415 data fit with biexponential',i)
    title(label1)
    
    ax2 = nexttile;
    %linearly scale fit to 470 data using robustfit
    
    FP.fit2 = robustfit(FP.fit1(temp_x),FP.data(:,3),'bisquare'); %scale using robust fit -- note you can "tune" this function -- but the default is often groovy enough
    %above we replace 3 with 2*i+1 to give the correct 470 data for each mouse
    FP.lin_fit = FP.fit1(temp_x)*FP.fit2(2)+FP.fit2(1); %save resulting scaled fit
    
    plot(FP.data(:,3)) %plot raw 470
    hold on
    plot(FP.lin_fit,'LineWidth',2) %overlay fit
    xlabel('frame number')
    ylabel('F (mean pixel value')
    label2=sprintf('%d linearly scaled biexponential fit over 470 data',i)
    title(label2)
    
    ax3 = nexttile;
    
    %we will save corrected data in cols 11-14 so the formula for these will
    %just be i+10
    FP.data(:,5) = 100*(FP.data(:,3)-(FP.lin_fit))./(FP.lin_fit); %divide 470 data by scaled fit
    plot(FP.data(:,5))
    title("470 divided by scaled fit")
    xlabel('frame number')
    ylabel('normalized F (dF/F%)')
    label3=sprintf('%d 470 divided by scaled fit',i)
    title(label3)
    
    linkaxes([ax1 ax2 ax3],'x')
    
    clear label1 label2 label3
    
    %corrected data are now saved in columns 5 of FP.data
    
    %% zscore
    FP.zscore(:,1)=FP.data(:,1); %keep system time in col 1
    FP.zscore(:,2)=FP.data(:,2);% time in elapsed min
    FP.zscore(:,3)=zscore(FP.data(:,5)) %z-scored data
    
    
    %% make peri-event plots
    
    timestamps(:,1)=FP.raw(:,8); %Digital input 0 column
    timestamps(:,2)=FP.raw(:,2);%system time column
    timestamps(:,3)=(timestamps(:,2)-startts)./60; %convert time to elapsed minutes
    
    %first we need to determine when each lever press happpens, so we
    % take the timestamp column from the raw data file and convert it
    %to a different format (logical array). then look at where the transitions
    %from 0 to 1 and 1 to 0 occur
    
    time_log=logical(timestamps(:,1)');
    eventstart_end(:,1)=strfind(time_log,[0 1])'; %gives index number of when press starts
    eventstart_end(:,2)=strfind(time_log,[1 0])'; %gives index number of when press ends
    %eventstart_end(1,:)=[] %remove first timestamp if this is the recording
    %start, not a tone/press
    
    %at this point we have the index number of these transitions, but what we
    %really care about is the associated timestamp. next we will pull the
    %timestamp in elapsed minutes fore ach
    
    for i=1:length(eventstart_end)-1
    
        eventstart_end(i,3)=timestamps(eventstart_end(i,1),3)
        eventstart_end(i,4)=timestamps(eventstart_end(i,2),3)
    end
    
    %then segment data for each tone
    
    %first,  we need to specify the number of datapoints to look at before and after
    %each tone start, change numbers as necessary
    
    FP.bl = framerate/2; %number of datapoints before event. with 30FPS per wavelength, this = 8s
    FP.seg_dur = framerate*1.5; %number of datapoints after event, 8s
    
    FP.ERF=[] %make empty matrix to fill in below
    
    for press = 1:length(eventstart_end)-1;
        temp = find(FP.zscore(:,2) >= eventstart_end(press,3)); %find all FP data indices that are greater than or equal to timestamp
        temp = temp(1); %take the first one
        FP.ERF.data(:,press) = FP.zscore(temp-FP.bl:temp+FP.seg_dur,3); %save in nice neat datastructure
    
        %and then normalize each trace so they all start at 0
        FP.ERF.data(:,press) = FP.ERF.data(:,press) - mean(FP.ERF.data(1:FP.bl,press));
    
        clear temp
    end
    
    FP.fr = 1/mean(diff(FP.data(:,1))); %calculate framerate
    FP.ERF_time = linspace(-FP.bl/FP.fr,FP.seg_dur/FP.fr,length(FP.ERF.data)); %create time vector -- time relative to event start
    
    %and finally, plot data. the black trace is the average
    %i am adding a marker at 0s to mark when the lever press occurs
    
    filename=(FP.file + ".xlsx")
    writematrix(FP.ERF.data, filename, 'Sheet', 'norm_data_light2')
    
    figure
    
    plot(FP.ERF_time,FP.ERF.data)
    hold on
    plot(FP.ERF_time,mean(FP.ERF.data,2),'k','LineWidth',1)
    xlabel('Time relative to light (seconds)')
    ylabel('dF/F (z-score')
    yline(0, 'Color', 'b')
    label4=FP.file+" "
    title(label4)
    xline(0, 'LineWidth',1)
    %xline(-30, 'LineWidth',1)
    plotname = FP.file + "light2.png";
    saveas(gcf, plotname)
    
    
    for i=1:height(eventstart_end)-1
        pre_response(i,1)=max(FP.ERF.data(1:(framerate/2)+1,i))
        pre_response(i,2)=mean(FP.ERF.data(1:(fframerate/2)+1,i))
    end
    
    for i=1:height(eventstart_end)-1
        response(i,1)=max(FP.ERF.data((framerate/2)+2:framerate,i))
        response(i,2)=mean(FP.ERF.data((framerate/2)+2:framerate,i))
    end
    
    
    %writematrix(pre_response, filename, 'Sheet', 'pre_response_light');
    writematrix(response, filename, 'Sheet', 'response_light2');
    
    %keep_var = 'fileList';  
    vars = who;  % Get all current variables
    for i = 1:length(vars)
        if ~strcmp(vars{i}, {'fileList', 'folderPath'})
            clear(vars{i});
        end
    end
    
end
   