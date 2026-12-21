function [AFP, AFP_peaks] = fft_libration(signal, dt, n_peaks, do_detrend_log, min_peak_prominence, min_period_diff)
    % Extract dominant frequencies from a signal using FFT
    % Peaks can be identified via optional log-log detrending and filtered by period spacing
    %
    % Inputs:
    %   signal     : time-domain input (e.g., arcsec)
    %   dt = 1/Fs  : time resolution
    %   n_peaks    : number of dominant peaks to extract (default: 10)
    %   do_detrend : logical flag to apply log-log detrending (default: false)
    %
    % Outputs:
    %   AFP       : [amplitude, frequency, phase] full FFT spectrum
    %   AFP_peaks : [amplitude, frequency, period] filtered peak summary

    Fs = 1/dt; %sampling frequency (samples per time unit)

    if nargin < 5
        min_peak_prominence = 1e-4;  %1e-4 1e-3
    end
    if nargin < 6
        min_period_diff = 0.01; %0.1
    end

    if nargin < 3 || isempty(n_peaks)
        n_peaks = 10;
    end
    if nargin < 4 || isempty(do_detrend_log)
        do_detrend_log = false;
    end

    L = length(signal);
    N = floor(L / 2);                    % Nyquist limit
    freqs = (Fs * (0:N) / L)';           % Frequency axis

    % --- FFT and amplitude spectrum ---
    Y = fft(signal);
    P2 = abs(Y / L);
    P1 = P2(1:N+1);
    P1(2:end-1) = 2 * P1(2:end-1);       % preserve total power
    amps_fft = P1;

    % --- Phase spectrum ---
    tol = 1e-10;
    Y(abs(Y) < tol) = 0;
    phase_spectrum = wrapTo2Pi(angle(Y));
    phases = phase_spectrum(1:N+1);

    % --- Optional log-log detrending (for peak finding only) ---
    if do_detrend_log
        small_val = 1e-12;
        log_freqs = log10(freqs(2:end));
        log_amps = log10(amps_fft(2:end) + small_val);
        coeffs = polyfit(log_freqs, log_amps, 1);
        baseline = polyval(coeffs, log_freqs);
        log_detrended = log_amps - baseline;
        amps_for_peaks = [0; 10.^log_detrended];  % pad DC with 0 ?
    else
        amps_for_peaks = amps_fft;
        amps_for_peaks(1) = 0;
    end

    [~, peak_locs] = findpeaks(amps_for_peaks, 'SortStr', 'descend', ...
                               'MinPeakProminence', max(amps_for_peaks)*min_peak_prominence);

    if isempty(peak_locs)
        warning("No significant peaks found.");
        AFP = [amps_fft, freqs, phases];
        AFP_peaks = [];
        return;
    end

    % --- Extract full info for identified peaks ---
    peak_freqs   = freqs(peak_locs);
    peak_amps    = amps_fft(peak_locs);  % use original amplitudes
    peak_phases  = phases(peak_locs);
    peak_periods = 1 ./ peak_freqs;

    % --- Remove near-duplicate periods ---

    peak_data = [peak_amps, peak_freqs, peak_phases, peak_periods];  % [amp, freq, phase, period]
    peak_data = sortrows(peak_data, -1);  % sort by amplitude descending

    selected = [];
    for i = 1:size(peak_data, 1)
        period_i = peak_data(i, 4);
        if isempty(selected) || all(abs(period_i - selected(:, 4)) >= min_period_diff)
            selected = [selected; peak_data(i, :)]; %#ok<AGROW>
        end
        if size(selected, 1) >= n_peaks
            break;
        end
    end

    % --- Final output ---
    AFP = [amps_fft, freqs, phases];                  % full spectrum
    AFP_peaks = selected(:, [1, 2, 3]);               % [amplitude, frequency, period]
end