`timescale 1ns/1ps

module folded_fir_approx_mac #(

    parameter COEFF_MEM_FILE = "coeffs_predist_q15.mem",
    parameter TRUNC_MEM_FILE = "trunc_levels.mem"

)(

    input  logic               clk,
    input  logic               rst_n,
    input  logic               in_valid,
    input  logic signed [11:0] x_in,

    output logic               out_valid,
    output logic signed [11:0] y_out

);

    // =====================================
    // PARAMETERS
    // =====================================

    localparam int TAPS_HALF  = 40;
    localparam int NUM_UNIQUE = 41;

    // =====================================
    // REGISTERS AND MEMORY
    // =====================================

    logic signed [11:0] x_pipe [0:79];

    logic signed [15:0] coeff_rom [0:NUM_UNIQUE-1];

    logic [7:0] trunc_rom [0:NUM_UNIQUE-1];


    // =====================================
    // LOAD MEMORY FILES
    // =====================================

    initial begin

        $readmemh(COEFF_MEM_FILE, coeff_rom);

        $readmemh(TRUNC_MEM_FILE, trunc_rom);

    end


    // =====================================
    // APPROXIMATE MULTIPLIER
    // =====================================

    function automatic logic signed [28:0] trunc_prod_29(

        input logic signed [28:0] prod_in,

        input logic [7:0] t_bits

    );

        logic [28:0] abs_p;
        logic [28:0] abs_t;
        logic [28:0] mask;

        begin

            if (t_bits == 0) begin

                trunc_prod_29 = prod_in;

            end

            else if (t_bits >= 29) begin

                trunc_prod_29 = 29'sd0;

            end

            else begin

                mask = ({29{1'b1}} << t_bits);

                abs_p = prod_in[28] ?
                        (~prod_in + 29'd1) : prod_in;

                abs_t = abs_p & mask;

                trunc_prod_29 = prod_in[28] ?
                                (~abs_t + 29'd1) : abs_t;

            end

        end

    endfunction


    // =====================================
    // FOLDED FIR MAC
    // =====================================

    always_ff @(posedge clk or negedge rst_n) begin

        integer k;

        logic signed [12:0] pre_sum;

        logic signed [28:0] raw_prod;

        logic signed [28:0] app_prod;

        logic signed [35:0] acc;

        logic signed [35:0] rounded;

        logic signed [35:0] shifted;


        if (!rst_n) begin

            for (k = 0; k <= 79; k = k + 1) begin

                x_pipe[k] <= 12'sd0;

            end

            y_out     <= 12'sd0;

            out_valid <= 1'b0;

        end

        else begin

            out_valid <= 1'b0;


            if (in_valid) begin

                // Initialize accumulator

                acc = 36'sd0;


                // =================================
                // 40 FOLDED COEFFICIENT PAIRS
                // =================================

                for (k = 0; k < TAPS_HALF; k = k + 1) begin

                    if (k == 0)

                        pre_sum = $signed(x_in) +
                                  $signed(x_pipe[79]);

                    else

                        pre_sum = $signed(x_pipe[k-1]) +
                                  $signed(x_pipe[79-k]);


                    // Exact multiplication

                    raw_prod =
                        $signed(pre_sum) *
                        $signed(coeff_rom[k]);


                    // Approximate multiplication

                    app_prod = trunc_prod_29(
                        raw_prod,
                        trunc_rom[k]
                    );


                    // Accumulation

                    acc = acc + app_prod;

                end


                // =================================
                // CENTRE COEFFICIENT
                // =================================

                pre_sum = $signed(x_pipe[39]);

                raw_prod =
                    $signed(pre_sum) *
                    $signed(coeff_rom[40]);

                app_prod = trunc_prod_29(
                    raw_prod,
                    trunc_rom[40]
                );

                acc = acc + app_prod;


                // =================================
                // ROUNDING AND OUTPUT
                // =================================

                rounded = acc - 36'sd2048;

                shifted = rounded >>> 15;

                y_out <= shifted[11:0];


                // Output valid

                out_valid <= 1'b1;


                // =================================
                // UPDATE INPUT DELAY LINE
                // =================================

                for (k = 79; k > 0; k = k - 1) begin

                    x_pipe[k] <= x_pipe[k-1];

                end

                x_pipe[0] <= x_in;

            end

        end

    end

endmodule