`timescale 1ns/1ps

module tb_stage3_freq_response;

    logic clk = 0;
    logic rst_n = 0;
    logic in_valid = 0;
    logic signed [11:0] x_in = 0;

    logic out_valid;
    logic signed [11:0] y_out;

    localparam integer FS = 360;
    localparam integer AMP = 1200;
    localparam integer N_SAMPLES = 3600;
    localparam integer SKIP = 360;
    localparam integer N_MEASURE = N_SAMPLES - SKIP;

    localparam real PI2 = 6.283185307179586;

    integer fd;
    integer current_freq = 0;
    integer output_count = 0;
    integer collecting = 0;

    real acc_out_sin = 0.0;
    real acc_out_cos = 0.0;
    real out_angle;

    folded_fir_approx_mac dut (
        .clk(clk),
        .rst_n(rst_n),
        .in_valid(in_valid),
        .x_in(x_in),
        .out_valid(out_valid),
        .y_out(y_out)
    );

    always #5 clk = ~clk;

    // Capture actual RTL output samples
    always @(posedge clk) begin
        if (out_valid && collecting) begin

            if (output_count >= SKIP) begin
                out_angle = PI2 * current_freq *
                            output_count / FS;

                acc_out_sin = acc_out_sin +
                              $itor(y_out) * $sin(out_angle);

                acc_out_cos = acc_out_cos +
                              $itor(y_out) * $cos(out_angle);
            end

            output_count = output_count + 1;
        end
    end

    task automatic run_frequency(input integer f);

        integer i;
        integer sample_value;

        real angle;
        real input_sin;
        real input_cos;
        real input_amp;
        real output_amp;
        real gain_db;

        begin

            current_freq = f;

            // Reset DUT for every frequency
            rst_n = 0;
            in_valid = 0;
            x_in = 0;
            collecting = 0;

            repeat (5) @(negedge clk);

            output_count = 0;
            acc_out_sin = 0.0;
            acc_out_cos = 0.0;

            input_sin = 0.0;
            input_cos = 0.0;

            collecting = 1;
            rst_n = 1;

            // Generate coherent sine wave
            for (i = 0; i < N_SAMPLES; i = i + 1) begin

                angle = PI2 * f * i / FS;

                sample_value = $rtoi(AMP * $sin(angle));

                if (i >= SKIP) begin
                    input_sin = input_sin +
                                sample_value * $sin(angle);

                    input_cos = input_cos +
                                sample_value * $cos(angle);
                end

                @(negedge clk);

                in_valid = 1;
                x_in = sample_value;

            end

            @(negedge clk);

            in_valid = 0;
            x_in = 0;

            // Allow pending outputs to complete
            repeat (100) @(negedge clk);

            collecting = 0;

            input_amp = (2.0 / N_MEASURE) *
                        $sqrt(input_sin*input_sin +
                              input_cos*input_cos);

            output_amp = (2.0 / N_MEASURE) *
                         $sqrt(acc_out_sin*acc_out_sin +
                               acc_out_cos*acc_out_cos);

            if (input_amp > 0.0 && output_amp > 0.0) begin

                gain_db = 20.0 * $ln(output_amp/input_amp)
                          / $ln(10.0);

                $fwrite(fd, "%0d,%.6f,%.6f,%.6f,%0d\n",
                        f, input_amp, output_amp,
                        gain_db, output_count);

            end
            else begin

                $fwrite(fd, "%0d,%.6f,%.6f,ERROR,%0d\n",
                        f, input_amp, output_amp,
                        output_count);

            end

            $display("Frequency %0d Hz completed", f);

        end

    endtask

    initial begin

        fd = $fopen("rtl_frequency_response.csv", "w");

        if (fd == 0) begin
            $display("ERROR: Cannot create CSV");
            $finish;
        end

        $fwrite(fd, "Frequency_Hz,Input_Amplitude,Output_Amplitude,Gain_dB,Output_Count\n");

        $display("Starting Stage 3 RTL Frequency Response Test");

        for (integer f = 1; f <= 179; f = f + 1) begin
            run_frequency(f);
        end

        $fclose(fd);

        $display("----------------------------------");
        $display("FREQUENCY RESPONSE TEST COMPLETED");
        $display("rtl_frequency_response.csv generated");
        $display("----------------------------------");

        $finish;

    end

endmodule
