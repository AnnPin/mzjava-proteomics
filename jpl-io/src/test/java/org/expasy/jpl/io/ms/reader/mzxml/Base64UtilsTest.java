package org.expasy.jpl.io.ms.reader.mzxml;

import org.junit.Assert;
import org.junit.Test;

/**
 * @author fnikitin
 * Date: 7/1/13
 */
public class Base64UtilsTest {

    @Test
    public void testDecode() throws Exception {

        byte[] expected = new byte[] {67, 45, 21, 85, 63, -107, -69, -96, 67, 52, -22, -85, 63, -84, 111, -36, 67, 90, -43, 86, 63, -89, -1, -66, 67, 98, 0, 0, 63, -74, -120, 87, 67, -123, 111, 126, 67, 31, -121, -56, 67, -122, 119, 20, 64, 47, 17, 28, 67, -116, -123, 17, 64, 16, 33, -46, 67, -115, 17, -128, 64, 117, -118, -41, 67, -115, 122, 68, 65, 38, 47, -34, 67, -114, 120, 79, 66, 41, 116, 72, 67, -106, 117, 86, 63, -112, 65, 23, 67, -105, -120, -59, 64, -24, 82, -54, 67, -103, -125, -108, 65, 25, 125, -43, 67, -101, 106, -85, 63, -104, -128, -68, 67, -99, -101, -89, 64, 31, -49, 89, 67, -94, 16, 31, 64, 7, 3, -46, 67, -94, 100, 112, 65, 98, 124, -99, 67, -92, -16, 74, 65, -70, -41, 43, 67, -90, 109, 103, 65, 17, 111, -115, 67, -89, 107, 68, 66, 6, 14, 104, 67, -88, 117, 86, 63, -64, -13, 115, 67, -88, -6, -35, 64, -79, -54, 120, 67, -87, 121, 79, 65, 12, -62, 96, 67, -84, 38, 35, 64, 86, 71, -106, 67, -80, 97, -21, 65, -111, 4, 99, 67, -79, -118, -85, 63, -85, 71, 43, 67, -75, 10, -85, 63, -75, -87, -99, 67, -71, 117, 86, 63, -121, 26, -127};

        String code = "Qy0VVT+Vu6BDNOqrP6xv3ENa1VY/p/++Q2IAAD+2iFdDhW9+Qx+H" +
                "yEOGdxRALxEcQ4yFEUAQIdJDjRGAQHWK10ONekRBJi/eQ454T0IpdEhDlnVW" +
                "P5BBF0OXiMVA6FLKQ5mDlEEZfdVDm2qrP5iAvEOdm6dAH89ZQ6IQH0AHA9JDomR" +
                "wQWJ8nUOk8EpButcrQ6ZtZ0ERb41Dp2tEQgYOaEOodVY/wPNzQ6j63UCxynhDqXlPQ" +
                "QzCYEOsJiNAVkeWQ7Bh60GRBGNDsYqrP6tHK0O1Cqs/tamdQ7l1Vj+HGoE=";

        // base 64 -> bytes (4 bytes -> 3 bytes) [Base64 holds on 6-bits]
        byte[] bytes = Base64Utils.decode(code);

        Assert.assertArrayEquals(expected, bytes);
    }
}


