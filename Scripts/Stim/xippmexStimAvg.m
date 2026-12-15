%% 1. Initialize Xippmex
path(path, 'C:\Program Files (x86)\Ripple\Trellis\Tools\xippmex');
if xippmex ~= 1
    error('Xippmex failed to initialize. Confirm Trellis is open and connected.');
end
%% 2. Recording & Window Settings
rec_elec    = 1;           % Recording electrode ID
stream_type = 'hires';     % 'raw'(30 kHz), 'hires'(2 kHz), or 'lfp'(1 kHz)
fs          = 2000;        % Must match stream_type sampling rate (Hz)
nip_fs      = 30000;       % Grapevine NIP master clock is always 30 kHz
pre_ms      = 10;          % Pre-TTL window (ms)
post_ms     = 100;         % Post-TTL window (ms)
buf_sec     = 2;           % 2-second circular history buffer
min_iti_ms    = 200;       % lockout window (ms; must exceed total train duration)
trig_count    = 0;
pending_trigs = [];
%% 3. Setup arrays
ticks_per_sample = nip_fs / fs;
buf_len     = buf_sec * fs;
pre_samp    = round((pre_ms / 1000) * fs);
post_samp   = round((post_ms / 1000) * fs);
t_axis      = linspace(-pre_ms, post_ms, pre_samp + post_samp + 1);
sta_sum     = zeros(1, length(t_axis));
data_buf    = zeros(1, buf_len);
time_buf    = zeros(1, buf_len);
min_iti_ticks = (min_iti_ms / 1000) * nip_fs;
last_train_ts = -inf;
%% 4. Live Plot Setup
% Flush stale packets from Xippmex buffers before starting
[~, ~]    = xippmex('cont', rec_elec, 1, stream_type);
[~, ~, ~] = xippmex('digin');
fig = figure('Name', 'Online STA (Digital Line 1 TTL)');
h_line = plot(t_axis, zeros(1, length(t_axis)), 'LineWidth', 1.5);
xline(0, '--r', 'TTL Rising Edge');
xlabel('Time relative to TTL (ms)');
ylabel('Amplitude (\muV)');
title('Triggers: 0');
%% 5. Real-Time Acquisition & Trigger Loop
try
    while ishandle(fig)
        % A. Poll continuous neural data
        [new_data, ts_start] = xippmex('cont', rec_elec, round(0.05 * fs), stream_type);
        if ~isempty(new_data)
            n_new     = size(new_data, 2);
            new_times = double(ts_start) + (0:(n_new - 1)) * ticks_per_sample;
            data_buf = [data_buf(n_new+1:end), double(new_data(1, :))];
            time_buf = [time_buf(n_new+1:end), new_times];
        end
        % B. Poll Digital Line 1 (SMA 1) for rising-edge TTLs
        [count, dig_ts, dig_events] = xippmex('digin');
        if count > 0
            for k = 1:count
                if bitand(dig_events(k).reason, 1) > 0 && dig_events(k).sma1 == 1
                    t_edge = double(dig_ts(k));
                    % Accept only if enough quiet time has passed since the previous train onset
                    if (t_edge - last_train_ts) >= min_iti_ticks
                        pending_trigs(end+1) = t_edge; 
                        last_train_ts = t_edge;
                    end
                end
            end
        end
        % C. Extract snippets once full post-TTL window is buffered
        if ~isempty(pending_trigs) && time_buf(end) > 0
            latest_ts  = time_buf(end);
            post_ticks = post_samp * ticks_per_sample;
            keep_mask  = true(size(pending_trigs));
            updated    = false;
            for i = 1:length(pending_trigs)
                t_ttl = pending_trigs(i);
                if latest_ts >= (t_ttl + post_ticks)
                    [~, idx0] = min(abs(time_buf - t_ttl));
                    if (idx0 - pre_samp) >= 1 && (idx0 + post_samp) <= buf_len
                        snippet = data_buf((idx0 - pre_samp):(idx0 + post_samp));
                        % Pre-stimulus baseline subtraction
                        snippet = snippet - mean(snippet(1:pre_samp));
                        sta_sum    = sta_sum + snippet;
                        trig_count = trig_count + 1;
                        updated    = true;
                    end
                    keep_mask(i) = false;
                end
            end
            pending_trigs = pending_trigs(keep_mask);
            if updated  % D. Update plot
                set(h_line, 'YData', sta_sum / trig_count);
                title(sprintf('Triggers: %d', trig_count));
                drawnow limitrate;
            end
        end
        pause(0.01);
    end
catch ME
    xippmex('close');
    rethrow(ME);
end
xippmex('close');