function [X_out, CO2_out, total_CO2, P_carbon_out, F2_future_out, Z_future_out, Carbonfootprint_out, price_ratio_out] = ...
    simulate_carbon_price(carbon_price, intensity, F_17, Z_17, L_17, EX_17, do_trade_reallocation)
% SIMULATE_CARBON_PRICE  Evaluate one carbon-price scenario.
%   The caller supplies emissions intensity and final demand for the chosen
%   scenario. Set do_trade_reallocation to 0 to keep the supplied sourcing
%   shares or 1 to update them using sectoral substitution elasticities.
%
%   carbon_price is in RMB/t CO2. intensity contains direct emissions in
%   Mt CO2 per 10,000 RMB of output. F_17, Z_17 and EX_17 contain final
%   demand, intermediate transactions and exports in units of 10,000 RMB.
%   L_17 is the baseline Leontief inverse.
%
%   Return output, direct emissions, total emissions, prices, final demand
%   by destination, intermediate transactions, carbon footprints by destination
%   and price ratios in that order.
%   See also RUN_MAIN_SIMULATION, RUN_CITY_DECOMPOSITION.

    n_city   = 313;
    n_sector = 42;
    n_total  = n_city * n_sector;

    % Normalize baseline prices to one. The factor 100 converts emissions
    % intensity from Mt CO2 per 10,000 RMB to tonnes of CO2 per RMB.
    base_price = ones(n_total,1);
    P_carbon = base_price + carbon_price * L_17 * (intensity * 100);

    % One substitution elasticity per MRIO sector, ordered from S1 to S42.
    sigma = [
        1.5
        2
        2
        2
        2
        1.5
        1.5
        2
        2
        2
        2
        2
        2
        2
        2
        2
        2
        2.5
        2.5
        2.5
        2.5
        2.5
        2.5
        2.5
        1.5
        1.5
        1.5
        1.5
        1.5
        1.5
        1.5
        2
        1.5
        1.5
        1.5
        1.5
        1.5
        1.5
        1.5
        1.5
        2
        1.5
    ];

    % Combine the five final-demand categories for each destination.
    F2_17 = zeros(n_total, n_city);
    for i = 1:n_city
        F2_17(:,i) = sum(F_17(:,(i-1)*5+1:(i-1)*5+5), 2);
    end

    if do_trade_reallocation == 0
        % Keep the supplied final demand and intermediate purchases unchanged.
        F2_future = F2_17;
        Z_future  = Z_17;
    else
        % Update final-demand sourcing using constant elasticity of substitution
        % (CES) weights. Preserve total purchases of each sector by destination.
        F2_future = zeros(size(F2_17));
        for i = 1:n_city
            for j = 1:n_sector
                idx = (j-1) + (0:n_city-1)*n_sector + 1;

                base_share = F2_17(idx,i);
                total_demand = sum(base_share);

                if total_demand == 0
                    continue;
                end

                a_s = base_share / total_demand;
                P_s = P_carbon(idx);
                sigma_f_j = sigma(j);

                % Retain initial shares if the weights cannot be normalized.
                CES_weight = a_s .* (P_s .^ (1 - sigma_f_j));
                if sum(CES_weight) > 0
                    CES_weight = CES_weight / sum(CES_weight);
                else
                    CES_weight = a_s;
                end

                F2_future(idx,i) = CES_weight * total_demand;
            end
        end

        % Reallocate purchases across suppliers within each input sector.
        % Preserve the input sector subtotal for each purchasing column.
        Z_future = zeros(size(Z_17));
        for i = 1:n_city
            for j = 1:n_sector
                idx_col = (j-1)*n_city + i;
                base_input = Z_17(:, idx_col);
                total_input = sum(base_input);

                if total_input == 0
                    continue;
                end

                Z_matrix = reshape(base_input, [n_sector, n_city]);
                industry_subtotals = sum(Z_matrix, 2);
                Z_matrix_new = zeros(n_sector, n_city);

                for k = 1:n_sector
                    if industry_subtotals(k) == 0
                        continue;
                    end

                    a_s = Z_matrix(k,:) / industry_subtotals(k);
                    idx_p = k + (0:n_city-1)*n_sector;
                    P_s = P_carbon(idx_p);
                    sigma_z_k = sigma(k);

                    CES_weight = a_s .* (P_s' .^ (1 - sigma_z_k));
                    if sum(CES_weight) > 0
                        CES_weight = CES_weight / sum(CES_weight);
                    else
                        CES_weight = a_s;
                    end

                    Z_matrix_new(k,:) = CES_weight * industry_subtotals(k);
                end

                Z_future(:, idx_col) = reshape(Z_matrix_new, [n_total,1]);
            end
        end
    end

    % Recalculate output, technical coefficients and the Leontief inverse.
    X_input = sum(Z_future,2) + sum(F2_future,2) + EX_17;
    A_future = Z_future ./ X_input';
    A_future(isnan(A_future)) = 0;
    A_future(isinf(A_future)) = 0;

    I = eye(size(A_future));
    L_future = inv(I - A_future);
    F_future = sum(F2_future,2);

    % Attribute supply-chain emissions to each final-demand destination.
    Multiplier = diag(intensity) * L_future;
    Carbonfootprint_out = zeros(n_total, n_city);
    for i = 1:n_city
        Carbonfootprint_out(:,i) = Multiplier * F2_future(:,i);
    end

    % Report direct emissions by region and sector, then sum across all rows.
    X_out = X_input;
    CO2_out = intensity .* X_out;
    total_CO2 = sum(CO2_out);
    price_ratio_out = P_carbon ./ base_price;
    P_carbon_out   = P_carbon;
    F2_future_out  = F2_future;
    Z_future_out   = Z_future;
end
