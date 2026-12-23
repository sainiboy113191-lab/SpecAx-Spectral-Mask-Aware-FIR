`timescale 1ns/1ps

module tb_stage3_spectral;

    logic clk = 0;
    logic rst_n;
    logic in_valid;
    logic signed [11:0] x_in;

    logic out_valid;
    logic signed [11:0] y_out;

    localparam integer N_TONE = 16384;
    localparam integer N_NOISE = 32768;

    logic signed [11:0] tone_mem [0:N_TONE-1];
    logic signed [11:0] noise_mem [0:N_NOISE-1];

    integer fd_tone;
    integer fd_noise;
    integer i;
    integer mode;

    folded_fir_approx_mac dut (
        .clk(clk),
        .rst_n(rst_n),
        .in_valid(in_valid),
        .x_in(x_in),
        .out_valid(out_valid),
        .y_out(y_out)
    );

    always #5 clk = ~clk;

    // Save RTL outputs
    always @(posedge clk) begin

        if (out_valid) begin

            if (mode == 1)
                $fwrite(fd_tone, "%0d\n", y_out);

            else if (mode == 2)
                $fwrite(fd_noise, "%0d\n", y_out);

        end

    end

    initial begin

        $display("STAGE 3 SPECTRAL VERIFICATION");

        $readmemh("tone_sweep_in.hex", tone_mem);
        $readmemh("white_noise_in.hex", noise_mem);

        fd_tone = $fopen("rtl_tone_out.txt", "w");
        fd_noise = $fopen("rtl_noise_out.txt", "w");

        if (fd_tone == 0 || fd_noise == 0) begin
            $display("ERROR: Cannot create output files");
            $finish;
        end

        rst_n = 0;
        in_valid = 0;
        x_in = 0;
        mode = 0;

        repeat (5) @(negedge clk);

        rst_n = 1;

        // =================================
        // TONE SWEEP
        // =================================

        $display("Running tone sweep...");

        mode = 1;

        for (i = 0; i < N_TONE; i = i + 1) begin

            @(negedge clk);

            in_valid = 1;
            x_in = tone_mem[i];

        end

        @(negedge clk);

        in_valid = 0;
        x_in = 0;

       repeat (2) @(negedge clk);

// =================================
// RESET BEFORE WHITE NOISE
// =================================

mode = 0;
rst_n = 0;
in_valid = 0;
x_in = 0;

repeat (5) @(negedge clk);

rst_n = 1;

repeat (1) @(negedge clk);

// =================================
// WHITE NOISE
// =================================

$display("Running white noise...");

mode = 2;

        for (i = 0; i < N_NOISE; i = i + 1) begin

            @(negedge clk);

            in_valid = 1;
            x_in = noise_mem[i];

        end

        @(negedge clk);

        in_valid = 0;
        x_in = 0;

        repeat (2) @(negedge clk);

        mode = 0;

        $fclose(fd_tone);
        $fclose(fd_noise);

        $display("--------------------------------");
        $display("SPECTRAL SIMULATION COMPLETED");
        $display("rtl_tone_out.txt generated");
        $display("rtl_noise_out.txt generated");
        $display("--------------------------------");

        $finish;

    end

endmodule