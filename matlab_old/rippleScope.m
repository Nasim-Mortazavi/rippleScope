function rippleScope()
    % RippleScope: simple SWR Review GUI
    % Data structure expected:
    % data1: raw, bandpassed, power
    % data2: spectrogram
    % data3: psd
    
    % Initialize
    fig = figure('Name', 'RippleScope - SWR Review', 'NumberTitle', 'off', ...
                 'Position', [100, 100, 1200, 800], ...
                 'KeyPressFcn', @keyPress);
    
    % GUI Data
    gui = struct();
    gui.currentIdx = 1;
    gui.data1 = [];  % raw, bandpassed, power
    gui.data2 = [];  % spectrogram
    gui.data3 = [];  % psd
    gui.labels = {};  % Store labels for each SWR
    gui.saveList = [];  % Indices marked for saving
    gui.forLaterList = [];  % Indices marked for later
    
    % Create axes for plots (3x2 layout)
    gui.ax1 = subplot(3, 2, 1); title('Raw Signal');
    gui.ax2 = subplot(3, 2, 2); title('Detected SWR on Bandpassed');
    gui.ax3 = subplot(3, 2, 3); title('Bandpassed Signal');
    gui.ax4 = subplot(3, 2, 4); title('Spectrogram');
    gui.ax5 = subplot(3, 2, 5); title('Normalized Power');
    gui.ax6 = subplot(3, 2, 6); title('PSD');
    
    % Create control panel
    controlPanel = uipanel('Position', [0.02 0.01 0.96 0.08]);
    
    % Navigation buttons
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'Previous', ...
              'Units', 'normalized', 'Position', [0.02 0.55 0.08 0.35], ...
              'Callback', @previousBtn);
    
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'Next', ...
              'Units', 'normalized', 'Position', [0.11 0.55 0.08 0.35], ...
              'Callback', @nextBtn);
    
    % Label buttons
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'SWR', ...
              'Units', 'normalized', 'Position', [0.25 0.55 0.08 0.35], ...
              'BackgroundColor', [0.8 1 0.8], ...
              'Callback', @(~,~)labelSWR('SWR'));
    
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'NOT SWR', ...
              'Units', 'normalized', 'Position', [0.34 0.55 0.08 0.35], ...
              'BackgroundColor', [1 0.8 0.8], ...
              'Callback', @(~,~)labelSWR('NOT_SWR'));
    
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'DOUBTED', ...
              'Units', 'normalized', 'Position', [0.43 0.55 0.08 0.35], ...
              'BackgroundColor', [1 1 0.8], ...
              'Callback', @(~,~)labelSWR('DOUBTED'));
    
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'Ripple ONLY', ...
              'Units', 'normalized', 'Position', [0.52 0.55 0.08 0.35], ...
              'BackgroundColor', [0.9 0.9 1], ...
              'Callback', @(~,~)labelSWR('RIPPLE_ONLY'));
    
    % Action buttons
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'For Later', ...
              'Units', 'normalized', 'Position', [0.66 0.55 0.08 0.35], ...
              'Callback', @forLaterBtn);
    
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'Save Results', ...
              'Units', 'normalized', 'Position', [0.75 0.55 0.1 0.35], ...
              'BackgroundColor', [0.7 0.9 1], ...
              'FontWeight', 'bold', ...
              'Callback', @saveResults);
    
    % Status text
    gui.statusText = uicontrol(controlPanel, 'Style', 'text', ...
                               'Units', 'normalized', 'Position', [0.02 0.05 0.83 0.4], ...
                               'HorizontalAlignment', 'left', ...
                               'String', 'Load data to begin...');
    
    % Load button
    uicontrol(controlPanel, 'Style', 'pushbutton', 'String', 'Load Data', ...
              'Units', 'normalized', 'Position', [0.87 0.55 0.1 0.35], ...
              'Callback', @loadData);
    
    guidata(fig, gui);
    
    %% Callback Functions
    
    function loadData(~, ~)
        gui = guidata(gcf);
        
        % Load first dataset (raw, bandpassed, power)
        [file1, path1] = uigetfile('*.mat', 'Select Data Set 1 (raw, bandpassed, power)');
        if file1 == 0, return; end
        gui.data1 = load(fullfile(path1, file1));
        
        % Load second dataset (spectrogram)
        [file2, path2] = uigetfile('*.mat', 'Select Data Set 2 (spectrogram)');
        if file2 == 0, return; end
        gui.data2 = load(fullfile(path2, file2));
        
        % Load third dataset (psd)
        [file3, path3] = uigetfile('*.mat', 'Select Data Set 3 (psd)');
        if file3 == 0, return; end
        gui.data3 = load(fullfile(path3, file3));
        
        % Determine number of SWRs (adapt based on your data structure)
        fields1 = fieldnames(gui.data1);
        % Assuming first field contains the data with SWRs in first dimension
        numSWRs = size(gui.data1.(fields1{1}), 1);
        
        gui.labels = cell(numSWRs, 1);
        gui.currentIdx = 1;
        
        guidata(gcf, gui);
        updatePlot();
    end
    
    function updatePlot()
        gui = guidata(gcf);
        
        if isempty(gui.data1)
            return;
        end
        
        idx = gui.currentIdx;
        
        % Get field names (adapt to your data structure)
        fields1 = fieldnames(gui.data1);
        fields2 = fieldnames(gui.data2);
        fields3 = fieldnames(gui.data3);
        
        % Plot raw signal
        axes(gui.ax1); cla;
        plot(gui.data1.(fields1{1})(idx, :));
        title('Raw Signal');
        
        % Plot bandpassed signal
        axes(gui.ax3); cla;
        plot(gui.data1.(fields1{2})(idx, :));
        title('Bandpassed Signal');
        
        % Plot normalized power
        axes(gui.ax5); cla;
        plot(gui.data1.(fields1{3})(idx, :));
        title('Normalized Power');
        
        % Plot detected SWR on bandpassed
        axes(gui.ax2); cla;
        plot(gui.data1.(fields1{2})(idx, :));
        hold on;
        plot(gui.data1.(fields1{1})(idx, :), 'r', 'LineWidth', 0.5);
        title('Detected SWR on Bandpassed');
        legend('Bandpassed', 'Raw');
        
        % Plot spectrogram
        axes(gui.ax4); cla;
        imagesc(gui.data2.(fields2{1})(:, :, idx));
        axis xy;
        colorbar;
        title('Spectrogram');
        
        % Plot PSD
        axes(gui.ax6); cla;
        plot(gui.data3.(fields3{1})(idx, :));
        title('PSD');
        
        % Update status
        numSWRs = size(gui.data1.(fields1{1}), 1);
        currentLabel = gui.labels{idx};
        if isempty(currentLabel)
            labelStr = 'Not labeled';
        else
            labelStr = currentLabel;
        end
        
        statusStr = sprintf('SWR %d/%d | Label: %s | Saved: %d | For Later: %d', ...
                           idx, numSWRs, labelStr, length(gui.saveList), length(gui.forLaterList));
        set(gui.statusText, 'String', statusStr);
        
        guidata(gcf, gui);
    end
    
    function nextBtn(~, ~)
        gui = guidata(gcf);
        if isempty(gui.data1), return; end
        
        fields1 = fieldnames(gui.data1);
        numSWRs = size(gui.data1.(fields1{1}), 1);
        
        if gui.currentIdx < numSWRs
            gui.currentIdx = gui.currentIdx + 1;
            guidata(gcf, gui);
            updatePlot();
        end
    end
    
    function previousBtn(~, ~)
        gui = guidata(gcf);
        if isempty(gui.data1), return; end
        
        if gui.currentIdx > 1
            gui.currentIdx = gui.currentIdx - 1;
            guidata(gcf, gui);
            updatePlot();
        end
    end
    
    function labelSWR(label)
        gui = guidata(gcf);
        if isempty(gui.data1), return; end
        
        gui.labels{gui.currentIdx} = label;
        
        % Auto-add to save list if labeled as SWR or RIPPLE_ONLY
        if strcmp(label, 'SWR') || strcmp(label, 'RIPPLE_ONLY')
            if ~ismember(gui.currentIdx, gui.saveList)
                gui.saveList = [gui.saveList, gui.currentIdx];
            end
        end
        
        guidata(gcf, gui);
        updatePlot();
        
        % Auto-advance to next
        nextBtn();
    end
    
    function forLaterBtn(~, ~)
        gui = guidata(gcf);
        if isempty(gui.data1), return; end
        
        if ~ismember(gui.currentIdx, gui.forLaterList)
            gui.forLaterList = [gui.forLaterList, gui.currentIdx];
        end
        
        guidata(gcf, gui);
        updatePlot();
    end
    
    function saveResults(~, ~)
        gui = guidata(gcf);
        if isempty(gui.data1), return; end
        
        [file, path] = uiputfile('swr_labels.mat', 'Save Labels');
        if file == 0, return; end
        
        labels = gui.labels;
        saveList = gui.saveList;
        forLaterList = gui.forLaterList;
        
        save(fullfile(path, file), 'labels', 'saveList', 'forLaterList');
        msgbox('Results saved successfully!', 'Success');
    end
    
    function keyPress(~, event)
        switch event.Key
            case 'rightarrow'
                nextBtn();
            case 'leftarrow'
                previousBtn();
            case '1'
                labelSWR('SWR');
            case '2'
                labelSWR('NOT_SWR');
            case '3'
                labelSWR('DOUBTED');
            case '4'
                labelSWR('RIPPLE_ONLY');
        end
    end
end
