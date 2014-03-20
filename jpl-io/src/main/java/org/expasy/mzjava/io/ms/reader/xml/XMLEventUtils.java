package org.expasy.mzjava.io.ms.reader.xml;

import com.google.common.base.Optional;

import javax.xml.namespace.QName;
import javax.xml.stream.XMLEventReader;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.events.Attribute;
import javax.xml.stream.events.Characters;
import javax.xml.stream.events.StartElement;
import javax.xml.stream.events.XMLEvent;
import java.io.Writer;

/**
 * @author fnikitin
 * Date: 6/27/13
 */
public class XMLEventUtils {

    /**
     * Seek to the next start tag
     * @param reader the xml reader
     * @param tagName the start element name to return
     * @return optional scan start element
     */
    public static Optional<StartElement> seekStartElement(XMLEventReader reader, String tagName) throws XMLStreamException {

        while (reader.hasNext()) {

            XMLEvent event = reader.nextEvent();

            if (event.isStartElement()) {

                StartElement se = event.asStartElement();

                if (se.getName().getLocalPart().equals(tagName)) {

                    return Optional.of(se);
                }
            }
        }

        return Optional.absent();
    }

    /**
     * Return the next start element only if match tagName.
     *
     * @param reader the xml reader
     * @param tagName the start element name to return
     * @return
     * @throws XMLStreamException
     */
    public static Optional<StartElement> nextStartElementIf(XMLEventReader reader, String tagName) throws XMLStreamException {

        while (reader.hasNext()) {

            XMLEvent event = reader.peek();

            // test the next start element for tagName and return anyway
            if (event.isStartElement()) {

                StartElement se = event.asStartElement();

                if (se.getName().getLocalPart().equals(tagName)) {

                    // consume this start element
                    reader.nextEvent();

                    return Optional.of(se);
                } else {

                    return Optional.absent();
                }
            }
            // consume all non-start elements
            else {

                reader.nextEvent();
            }
        }

        return Optional.absent();
    }

    public static Optional<Characters> seekNextCharacters(XMLEventReader reader) throws XMLStreamException {

        while (reader.hasNext()) {

            XMLEvent event = reader.nextEvent();

            if (event.isCharacters()) {

                Characters chars = event.asCharacters();

                if (reader.peek().isCharacters()) {

                    throw new XMLStreamException("Please set property 'javax.xml.stream.isCoalescingproperty' of XMLInputFactory to true !");
                }

                if (!chars.isWhiteSpace()) {

                    return Optional.of(chars);
                }
            }
        }

        return Optional.absent();
    }

    public static Optional<Characters> nextCharacters(XMLEventReader reader) throws XMLStreamException {

        if (reader.hasNext()) {

            XMLEvent event = reader.nextEvent();

            if (event.isCharacters()) {

                Characters chars = event.asCharacters();

                if (reader.peek().isCharacters()) {

                    throw new XMLStreamException("Please set property 'javax.xml.stream.isCoalescingproperty' of XMLInputFactory to true !");
                }

                if (!chars.isWhiteSpace()) {

                    return Optional.of(chars);
                }
            } else {

                Optional.absent();
            }
        }

        return Optional.absent();
    }

    public static Optional<String> getOptionalAttribute(StartElement startElement, String attributeName) {

        Attribute attribute = startElement.getAttributeByName(QName.valueOf(attributeName));

        if (attribute != null) {

            return Optional.of(attribute.getValue());
        }

        return Optional.absent();
    }

    public static String getMandatoryAttribute(StartElement startElement, String attributeName, String... alternateNames) throws XMLStreamException {

        Optional<String> optAttribute = XMLEventUtils.getOptionalAttribute(startElement, attributeName);

        if (optAttribute.isPresent()) {

            return optAttribute.get();
        } else {

            for(String name : alternateNames) {

                optAttribute = XMLEventUtils.getOptionalAttribute(startElement, name);

                if(optAttribute.isPresent()) return optAttribute.get();
            }
        }

        throw new XMLStreamException("mandatory attribute "+attributeName+" is missing from start element "+startElement.getName().getLocalPart()+"!");
    }

    public static <E extends XMLEvent> E getMandatoryXMLEvent(Optional<E> mandatoryEvent, String message) throws XMLStreamException {

        if (mandatoryEvent.isPresent()) {

            return mandatoryEvent.get();
        }

        throw new XMLStreamException(message + ": XMLEvent is missing!");
    }

    /**
     * Return every events until reaching start element named <code>tagName</code>
     * @param reader
     * @param tagName
     * @return absent if start element named <code>tagName</code> or end of file
     * @throws XMLStreamException
     */
    private static Optional<XMLEvent> nextEventUntilStartElement(XMLEventReader reader, String tagName) throws XMLStreamException {

        if (reader.hasNext()) {

            XMLEvent event = reader.peek();

            if (event.isStartElement()) {

                StartElement se = event.asStartElement();

                if (se.getName().getLocalPart().equals(tagName)) {

                    return Optional.absent();
                }
            }

            return Optional.of(reader.nextEvent());
        }

        // no more events
        return Optional.absent();
    }

    public static void writeAllEventsUntilStartElement(XMLEventReader reader, String tagName, Writer writer) throws XMLStreamException {

        while(reader.hasNext()) {

            Optional<XMLEvent> optEvent = XMLEventUtils.nextEventUntilStartElement(reader, tagName);

            if (optEvent.isPresent()) {

                optEvent.get().writeAsEncodedUnicode(writer);
            } else {

                break;
            }
        }
    }

}
