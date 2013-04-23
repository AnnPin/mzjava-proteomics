package org.expasy.jpl.io;

import org.junit.Assert;
import org.junit.Test;

import java.io.IOException;

/**
 * @author fnikitin
 * Date: 4/19/13
 */
public class MonitoredIterativeReaderTest {

    @Test
    public void test() throws IOException {

        int maxIteration = 10;

        MonitoredIterativeReader reader = new MonitoredIterativeReader(new MockIterativeReader(maxIteration));

        int i=1;
        while (reader.hasNext()) {

            reader.next();

            Assert.assertEquals(i, reader.getValue());

            i++;
        }

        Assert.assertEquals(maxIteration, reader.getValue());
        reader.close();

        Assert.assertEquals(0, reader.getValue());
    }

    @Test
    public void test2() throws IOException {

        int maxIteration = 10;

        MonitoredIterativeReader reader = new MonitoredIterativeReader(new MockMaxcountIterativeReader(maxIteration));

        int i=1;
        while (reader.hasNext()) {

            reader.next();

            Assert.assertEquals(i, reader.getValue());

            i++;
        }

        Assert.assertEquals(maxIteration, reader.getValue());
        reader.close();

        Assert.assertEquals(0, reader.getValue());
    }

    private static class MockIterativeReader implements IterativeReader<Integer> {

        private int count;
        protected int maxIteration;

        MockIterativeReader(int maxIteration) {

            this.maxIteration = maxIteration;
        }

        @Override
        public boolean hasNext() throws IOException {

            return count < maxIteration;
        }

        @Override
        public Integer next() throws IOException {

            return count++;
        }

        @Override
        public void close() throws IOException {

        }

    }

    private static class MockMaxcountIterativeReader extends MockIterativeReader implements MaxIterationCountAware {

        MockMaxcountIterativeReader(int maxIteration) {

            super(maxIteration);
        }

        @Override
        public int getNumOfMaximumIteration() {

            return maxIteration;
        }
    }
}
