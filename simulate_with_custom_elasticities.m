function [X_out, CO2_out, total_CO2, P_carbon_out, F2_future_out, Z_future_out, Carbonfootprint_out, price_ratio_out] = simulate_with_custom_elasticities(...
    carbon_price, intensity, F_17, Z_17, L_17, EX_17, sigma)
% SIMULATE_WITH_CUSTOM_ELASTICITIES  Vary sectoral elasticities.
%   Use one substitution elasticity per MRIO sector, ordered from S1 to S42.
%   Both final and intermediate demand are reallocated across suppliers.
%
%   carbon_price is in RMB/t CO2. intensity contains direct emissions in
%   Mt CO2 per 10,000 RMB of output. F_17, Z_17 and EX_17 contain final
%   demand, intermediate transactions and exports in units of 10,000 RMB.
%   L_17 is the baseline Leontief inverse.
%
%   Return output, direct emissions, total emissions, prices, final demand
%   by destination, intermediate transactions, carbon footprints by destination
%   and price ratios in that order.
%   See also RUN_SENSITIVITY_ANALYSIS.

    % Normalize baseline prices to one. The factor 100 converts emissions
    % intensity from Mt CO2 per 10,000 RMB to tonnes of CO2 per RMB.
    base_price = ones(42*313,1);
    P_carbon = base_price + carbon_price * L_17 * (intensity * 100);
    P_carbon2 = reshape(P_carbon, [42,313]);

    % Combine the five final-demand categories for each destination.
    F2_17 = zeros(313*42, 313);
    for i = 1:313
        F2_17(:,i) = sum(F_17(:,(i-1)*5+1:(i-1)*5+5), 2);
    end

    % Use constant elasticity of substitution (CES) weights to reallocate
    % each destination's demand for a sector across supplying regions.
    F2_future = zeros(size(F2_17));
    for i = 1:313
        for j = 1:42
            idx = (j-1) + (0:42:42*312) + 1;
            base_share = F2_17(idx,i);
            total_demand = sum(base_share);
            if total_demand == 0, continue; end
            a_s = base_share / total_demand;
            P_s = P_carbon(idx);
            sigma_f_j = sigma(j);
            CES_weight = a_s .* (P_s .^ (1 - sigma_f_j));
            CES_weight = CES_weight / sum(CES_weight);
            F2_future(idx,i) = CES_weight * total_demand;
        end
    end

    % Reallocate purchases across suppliers within each input sector.
    % Preserve the input sector subtotal for each purchasing column.
    Z_future = zeros(size(Z_17));
    for i = 1:313
        for j = 1:42
            idx_col = (j-1)*313 + i;
            base_input = Z_17(:, idx_col);
            total_input = sum(base_input);
            if total_input == 0, continue; end

            Z_matrix = reshape(base_input, [42, 313]);
            industry_subtotals = sum(Z_matrix, 2);
            Z_matrix_new = zeros(42, 313);

            for k = 1:42
                if industry_subtotals(k) == 0, continue; end
                a_s = Z_matrix(k,:) / industry_subtotals(k);
                idx_p = k + (0:312)*42;
                P_s = P_carbon(idx_p);
                sigma_z_k = sigma(k);
                CES_weight = a_s .* (P_s' .^ (1 - sigma_z_k));
                CES_weight = CES_weight / sum(CES_weight);
                Z_matrix_new(k,:) = CES_weight * industry_subtotals(k);
            end
            Z_future(:, idx_col) = reshape(Z_matrix_new, [13146, 1]);
        end
    end

    % Recalculate output, technical coefficients and the Leontief inverse.
    X_input = sum(Z_future,2) + sum(F2_future,2) + EX_17;
    A_future = Z_future ./ X_input';
    A_future(isnan(A_future)) = 0; A_future(isinf(A_future)) = 0;
    L_future = inv(eye(size(A_future)) - A_future);

    F_future = sum(F2_future,2);
    % Attribute supply-chain emissions to each final-demand destination.
    Multiplier = diag(intensity)*L_future;

    for i=1:313
        Carbonfootprint_out(:,i) = Multiplier * F2_future(:,i);
    end

    % Report direct emissions by region and sector, then sum across all rows.
    X_out = X_input;
    CO2_out = intensity .* X_out;
    total_CO2 = sum(CO2_out);
    price_ratio_out = P_carbon ./ base_price;

    P_carbon_out = P_carbon;
    F2_future_out = F2_future;
    Z_future_out = Z_future;
end
