/*
 * Copyright (c) 2017-2026 ETH Zürich
 *
 * This file is part of bdmm-prime.
 *
 * bdmm-prime is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or (at
 * your option) any later version.
 *
 * bdmm-prime is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with bdmm-prime. If not, see <https://www.gnu.org/licenses/>.
 */

package bdmmprime.distribution.flow;

import beast.base.core.Log;
import org.junit.jupiter.api.extension.AfterEachCallback;
import org.junit.jupiter.api.extension.BeforeEachCallback;
import org.junit.jupiter.api.extension.ExtensionContext;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * JUnit extension that fails a test if the flow engine falls back to the classic engine. The fallback returns the
 * classic likelihood, so a comparison of the two engines would pass without testing the flow engine.
 * <p>
 * The flow engine logs every failed evaluation at debug level, which is what this extension looks for.
 */
public class NoFlowFallbackExtension implements BeforeEachCallback, AfterEachCallback {

    private PrintStream originalStream;
    private ByteArrayOutputStream capturedOutput;

    @Override
    public void beforeEach(ExtensionContext context) {
        this.startCapturing();
    }

    /**
     * Starts to capture the debug log.
     */
    void startCapturing() {
        this.originalStream = Log.debug;
        this.capturedOutput = new ByteArrayOutputStream();
        Log.debug = new PrintStream(this.capturedOutput, true);
    }

    @Override
    public void afterEach(ExtensionContext context) {
        assertEquals(List.of(), this.stopCapturing(), "The flow engine fell back to the classic engine.");
    }

    /**
     * Restores the debug log and returns the failed flow evaluations that were logged in the meantime.
     */
    List<String> stopCapturing() {
        Log.debug = this.originalStream;
        return this.capturedOutput.toString().lines().filter(
                line -> line.matches("Evaluation \\d+ failed during .*")
        ).toList();
    }

}
