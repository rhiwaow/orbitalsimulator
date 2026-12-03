package org.orbitalsimulator;

import org.junit.jupiter.api.Test;
import java.util.ArrayList;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.Executors;
import java.util.concurrent.TimeUnit;
import static org.junit.jupiter.api.Assertions.*;

class StateAtCacheTest {
    private static final KeplerOrbit ORBIT = new KeplerOrbit(
            7_000_000.0, 0.001, 0.2, 0.3, 0.4, 0.5, 3.986004418e14);

    @Test
    void reusesOnlyTheExactSatelliteAndTimeKey() {
        StateAtCache cache = new StateAtCache();
        OrbitState first = cache.stateAt(10L, ORBIT, 12.5);
        OrbitState repeated = cache.stateAt(10L, ORBIT, 12.5);
        OrbitState otherSatellite = cache.stateAt(11L, ORBIT, 12.5);
        OrbitState otherTime = cache.stateAt(10L, ORBIT, Math.nextUp(12.5));
        assertSame(first, repeated);
        assertNotSame(first, otherSatellite);
        assertNotSame(first, otherTime);
        assertEquals(1, cache.hits());
        assertEquals(3, cache.misses());
        assertEquals(3, cache.size());
    }

    @Test
    void concurrentRequestsForOneKeyShareOnePropagation() throws Exception {
        StateAtCache cache = new StateAtCache();
        int callers = 12;
        var ready = new CountDownLatch(callers);
        var start = new CountDownLatch(1);
        try (var executor = Executors.newFixedThreadPool(callers)) {
            var results = new ArrayList<java.util.concurrent.Future<OrbitState>>();
            for (int i = 0; i < callers; i++) {
                results.add(executor.submit(() -> {
                    ready.countDown();
                    assertTrue(start.await(5, TimeUnit.SECONDS));
                    return cache.stateAt(42L, ORBIT, 123.456);
                }));
            }
            assertTrue(ready.await(5, TimeUnit.SECONDS));
            start.countDown();
            OrbitState first = results.getFirst().get(5, TimeUnit.SECONDS);
            for (var result : results) assertSame(first, result.get(5, TimeUnit.SECONDS));
        }
        assertEquals(1, cache.misses());
        assertEquals(callers - 1, cache.hits());
    }
}
